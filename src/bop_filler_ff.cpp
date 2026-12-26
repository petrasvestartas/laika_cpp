#include "bop_filler_internal.h"
#include "bop_gaps.h"
#include "nurbs_implicit.h"
#include <iterator>

namespace laika_cpp::bop::detail {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Shared searches
// ═══════════════════════════════════════════════════════════════════════════

/// Sort indices and keep each once.
void sort_once(std::vector<int>& list) {

    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
}

/// Add the vertices at both ends of a block to a list.
void add_ends(const DS& ds, const PaveBlock& block, std::vector<int>& list) {

    list.push_back(ds.real(block.first.vertex));
    list.push_back(ds.real(block.last.vertex));
}

/// Return whether some pave stands at a vertex.
bool has_vertex(const DS& ds, const std::vector<Pave>& paves, int v) {

    for (const Pave& p : paves)
        if (ds.real(p.vertex) == v)
            return true;

    return false;
}

/// Return the first pave within a parameter step of a place, null for none.
const Pave* pave_near(const std::vector<Pave>& paves, double t, double step) {

    for (const Pave& p : paves)
        if (std::abs(p.t - t) <= step)
            return &p;

    return nullptr;
}

/// Return whether the ball of a vertex touches that of an end of a block.
bool touches_end(const Filler& filler, const PaveBlock& block, int v) {

    for (int end : {block.first.vertex, block.last.vertex})
        if (filler.at(v).distance(filler.at(end)) <= filler.tol(v) + filler.tol(end))
            return true;

    return false;
}

/// Return whether a vertex cuts the block of an edge, away from its ends.
bool cuts_block(const Filler& filler, const PaveBlock& block, int v) {

    if (block.edge < 0 || block.first.vertex == v || block.last.vertex == v)
        return false;

    const double reach = filler.tol(v) + filler.ds.block_tolerance(block) + filler.ds.fuzzy;

    return filler.on_block(block, filler.at(v), reach) && !touches_end(filler, block, v);
}

/// Return the pcurve of a section on its first or its second face.
const Curve& pcurve_on(const Section& c, int side) {

    if (side)
        return *c.pcurve_b;

    return *c.pcurve_a;
}

/// Return whether a section at a parameter lies in both its faces.
bool in_both_faces(const DS& ds, const Section& c, double t) {
    return ds.faces[c.face_a].region.state(c.pcurve_a->point_at(t)) >= 0 &&
        ds.faces[c.face_b].region.state(c.pcurve_b->point_at(t)) >= 0;
}

/// Return whether the foot of a point on a face lies in it.
bool lies_in(const DS& ds, int f, const Point& p) {

    const std::pair<double, double> uv = ds.surface_of(ds.faces[f]).closest_parameters(p);
    const double u = uv.first;
    const double v = uv.second;

    return ds.faces[f].region.state(Point(u, v, 0)) >= 0;
}

/// Return the point of a curve nearest to a point.
Point foot_on(const Curve& c, const Point& p) {

    const std::pair<double, double> t_range = c.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;

    return c.point_at(parameter(
        c,
        p,
        t0,
        t1
    ));
}

/// Take a block out of the sections of a face.
void drop_section(DS& ds, int f, int block) {

    std::vector<int>& list = ds.faces[f].sc_blocks;
    list.erase(std::remove(list.begin(), list.end(), block), list.end());
    ds.pcurves.erase({block, f});
}

/// Put a block among the sections of a face, unless it lies there already.
void add_section(Filler& filler, int f, int block) {

    DS& ds = filler.ds;
    Face& face = ds.faces[f];

    if (filler.face_has(face, block))
        return;

    const PaveBlock& kept = ds.blocks[block];
    face.sc_blocks.push_back(block);
    ds.pcurves[{block, f}] = owned(project(
        ds.block_curve(kept),
        kept.first.t,
        kept.last.t,
        ds.surface_of(face),
        ds.poles(kept, f)
    ));
}

/// Return whether a vertex stands on an edge that bounds a face and is no seam of it.
bool on_boundary(const Filler& filler, int f, int v) {

    const Face& face = filler.ds.faces[f];

    for (int e : face.edges)
        if (filler.has_pave(e, v) && !holds_index(face.seams, e))
            return true;

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Crossings of nearly coincident faces
// ═══════════════════════════════════════════════════════════════════════════

/// Follows the curve along which two faces pass through each other at a small angle.
struct CrossingTrace {

    /// A point both surfaces hold and the way their crossing runs there.
    struct Place {
        Point p; // The point.
        Vector way; // Unit tangent of the crossing.
    };

    /// The fitted crossing and how far it leaves the surfaces.
    struct Fit {
        NurbsCurve world; // The crossing.
        std::array<NurbsCurve, 2> pcurves; // Its image on each face, over the same parameter.
        double off = 1e300; // Greatest distance between the three.
        std::array<int, 2> ends{-1, -1}; // Vertices it joins, -1 where it leaves at none.
    };

    const Filler& filler; // Filler the faces are in.
    std::array<int, 2> faces; // The two faces.
    double size = 0.0; // Longest side of the boxes of the faces.
    std::map<int, Place> stops{}; // Crossings a trace may end at, moved onto both surfaces.

    /// Let a trace end at the vertices of both faces that lie near their crossing.
    void add_stops(const std::vector<int>& vertices) {

        for (int side : {0, 1}) {
            const Box& box = filler.ds.faces[faces[side]].box;

            for (int axis : {0, 1, 2})
                size = std::max(size, box.hi[axis] - box.lo[axis]);
        }

        for (int v : vertices) {
            const double reach = std::max(filler.ds.vertices[v].reach, filler.tol(v));
            Place place;

            if (settle(filler.at(v), std::min(reach, 0.01 * size), place))
                stops[v] = place;
        }
    }

    /// Return the surface of one of the faces.
    const Surface& surface(int side) const {
        return filler.ds.surface_of(filler.ds.faces[faces[side]]);
    }

    /// Return the parameters on one of the surfaces nearest to a point.
    Point foot(int side, const Point& p) const {

        const std::pair<double, double> uv = surface(side).closest_parameters(p);

        return Point(uv.first, uv.second, 0);
    }

    /// Move a point by no more than a limit onto both surfaces, false where they do not cross.
    bool settle(const Point& from, double limit, Place& place) const {

        const Surface& a = surface(0);
        const Surface& b = surface(1);
        place.p = from;

        for (int k = 0; k < 12; ++k) {
            const Point ua = foot(0, place.p);
            const Point q = a.point_at(ua[0], ua[1]);
            const Point ub = foot(1, q);
            const Vector na = a.normal_at(ua[0], ua[1]).normalized();
            const Vector nb = b.normal_at(ub[0], ub[1]).normalized();
            const Vector rise = nb - na * na.dot(nb);
            const double slope = rise.dot(rise);

            if (!(slope > 1e-22) || q.distance(from) > limit)
                return false;

            const Vector gap = q - b.point_at(ub[0], ub[1]);
            const double height = gap.dot(nb);
            const Vector step = rise * (-height / slope);
            place.way = na.cross(rise).normalized();

            if (step.magnitude() <= 1e-3 * confusion || (k > 3 && std::abs(height) <= 1e-13)) {
                place.p = q;

                return gap.magnitude() <= confusion;
            }

            place.p = q + step;
        }

        return false;
    }

    /// Return whether a point lies in both faces.
    bool in_faces(const Point& p) const {

        for (int side : {0, 1})
            if (filler.ds.faces[faces[side]].region.state(foot(side, p)) < 0)
                return false;

        return true;
    }

    /// Return whether a point is on the rim of a face or beyond it.
    bool on_rim(const Point& p) const {

        for (int side : {0, 1})
            if (filler.ds.faces[faces[side]].region.state(foot(side, p)) <= 0)
                return true;

        return false;
    }

    /// Drop the points crowded together where the steps shrank toward the end of a trace.
    static void spread(std::vector<Point>& points) {

        for (size_t n = points.size(); n > 3; n = points.size()) {
            const double last = points[n - 1].distance(points[n - 2]);

            if (last >= points[n - 2].distance(points[n - 3]))
                return;

            points.erase(points.end() - 2);
        }
    }

    /// Return how far a point is from a step of the trace.
    static double beside(const Point& p, const Point& from, const Point& to) {

        const Vector step = to - from;
        const double length = step.dot(step);

        if (!(length > 0.0))
            return p.distance(from);

        return p.distance(from + step * std::clamp((p - from).dot(step) / length, 0.0, 1.0));
    }

    /// Return the stop a step of the trace runs through, -1 for none.
    int stop_at(int start, const Point& from, const Point& to) const {

        const double near = 0.1 * from.distance(to);

        for (const std::pair<const int, Place>& stop : stops)
            if (stop.first != start && beside(stop.second.p, from, to) <= near)
                return stop.first;

        return -1;
    }

    /// Return the stop whose vertex is nearest to the step that leaves the faces, -1 for none.
    int exit_at(int start, const Point& from, const Point& to) const {

        int found = -1;
        double least = 0.01 * size;

        for (const std::pair<const int, Place>& stop : stops) {
            const double off = beside(filler.at(stop.first), from, to);

            if (stop.first != start && off < least) {
                found = stop.first;
                least = off;
            }
        }

        return found;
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

            if (settle(ahead, 0.25 * step, to)) {
                const double turn = to.way.dot(from.way);

                if (turn > 0.995)
                    return true;
            }

            step *= 0.5;
        }

        return false;
    }

    /// Follow the crossing one way to the next crossing, -1 where it leaves the faces at none.
    int follow(
        Place here,
        int start,
        double sense,
        double longest,
        std::vector<Point>& points
    ) const {

        double step = 0.25 * longest;
        points = {here.p};

        for (int k = 0; k < 1000; ++k) {
            Place next;

            if (!advance(
                here,
                sense,
                step,
                next
            )) {
                if (!on_rim(here.p))
                    points.clear();

                return exit_at(start, here.p, here.p);
            }

            const int stop = stop_at(start, here.p, next.p);

            if (stop >= 0) {
                points.push_back(stops.at(stop).p);

                return stop;
            }

            if (!in_faces(next.p)) {
                const int out = exit_at(start, here.p, next.p);

                if (out >= 0)
                    points.push_back(stops.at(out).p);
                else
                    points.push_back(next.p);

                return out;
            }

            points.push_back(next.p);
            here = next;
            step = std::min(1.5 * step, longest);
        }

        points.clear();

        return -1;
    }

    /// Return how far an end of the points is from the vertex it runs to.
    Vector offset(int v, const Point& p) const {

        if (v < 0)
            return Vector(0.0, 0.0, 0.0);

        return filler.at(v) - p;
    }

    /// Shift the points smoothly along the first surface until the ends are at their vertices.
    void join_ends(const std::array<int, 2>& ends, std::vector<Point>& points) const {

        const Vector first = offset(ends[0], points.front());
        const Vector last = offset(ends[1], points.back());
        const double count = static_cast<double>(points.size() - 1);

        for (size_t i = 0; i < points.size(); ++i) {
            const double s = static_cast<double>(i) / count;
            const Point uv = foot(0, points[i] + first * (1.0 - s) + last * s);
            points[i] = surface(0).point_at(uv[0], uv[1]);
        }
    }

    /// Return the image of the points on one surface, without a jump at its seam.
    std::vector<Point> images(int side, const std::vector<Point>& points) const {

        const Surface& s = surface(side);
        std::vector<Point> found;

        for (const Point& p : points) {
            Point uv = foot(side, p);

            for (int dir : {0, 1}) {
                const double period = s.period(dir);

                if (period > 0.0 && !found.empty())
                    uv[dir] -= period * std::round((uv[dir] - found.back()[dir]) / period);
            }

            found.push_back(uv);
        }

        return found;
    }

    /// Fit the crossing through its points and measure it between them.
    void fit(const std::vector<Point>& points, Fit& made) const {

        std::vector<double> places{0.0};
        made.off = 1e300;

        for (size_t i = 1; i < points.size(); ++i) {
            const double length = points[i].distance(points[i - 1]);

            if (!(length > 0.0))
                return;

            places.push_back(places.back() + length);
        }

        made.world = NurbsCurve::create_interpolated(points, places);

        for (int side : {0, 1})
            made.pcurves[side] = NurbsCurve::create_interpolated(images(side, points), places);

        double worst = 0.0;

        for (size_t i = 0; i + 1 < places.size(); ++i)
            for (double s : {0.0, 0.25, 0.5, 0.75, 1.0}) {
                const double t = places[i] + s * (places[i + 1] - places[i]);
                const Point p = made.world.point_at(t);

                for (int side : {0, 1}) {
                    const Point uv = made.pcurves[side].point_at(t);
                    const Point q = surface(side).point_at(uv[0], uv[1]);
                    const double off = q.distance(p);

                    if (!(off < 1e300))
                        return;

                    worst = std::max(worst, off);
                }
            }

        made.off = worst;
    }

    /// Trace the crossing from a vertex, finer until the fit is held, false where it is not.
    bool run(int start, double held, Fit& best) const {

        if (stops.find(start) == stops.end())
            return false;

        for (double sense : {1.0, -1.0}) {
            double longest = 0.2 * size;

            for (int k = 0; k < 9; ++k, longest *= 0.5) {
                std::vector<Point> points;
                const int end = follow(
                    stops.at(start),
                    start,
                    sense,
                    longest,
                    points
                );

                if (points.size() < 3 && end < 0)
                    break;

                if (points.size() < 3)
                    continue;

                spread(points);
                best.ends = {start, end};
                join_ends(best.ends, points);
                fit(points, best);

                if (best.off <= held)
                    return true;
            }
        }

        return false;
    }

    /// Trace the crossing both ways from a place on it, false where the fit is not held.
    bool run_through(const Place& seed, double held, Fit& best) const {

        double longest = 0.1 * size;

        for (int k = 0; k < 9; ++k, longest *= 0.5) {
            std::vector<Point> points;
            std::vector<Point> ahead;
            best.ends[0] = follow(
                seed,
                -1,
                -1.0,
                longest,
                points
            );
            best.ends[1] = follow(
                seed,
                -1,
                1.0,
                longest,
                ahead
            );

            if (points.empty() || ahead.empty())
                return false;

            spread(points);
            spread(ahead);
            std::reverse(points.begin(), points.end());
            points.insert(points.end(), ahead.begin() + 1, ahead.end());

            if (points.size() < 3)
                continue;

            join_ends(best.ends, points);
            fit(points, best);

            if (best.off <= held)
                return true;
        }

        return false;
    }

    /// Return how high a place of the first face is over the second, 0 where it is not over it.
    double height(const Point& uv) const {

        if (filler.ds.faces[faces[0]].region.state(uv) <= 0)
            return 0.0;

        const Point q = surface(0).point_at(uv[0], uv[1]);
        const Point ub = foot(1, q);

        if (filler.ds.faces[faces[1]].region.state(ub) < 0)
            return 0.0;

        return (q - surface(1).point_at(ub[0], ub[1]))
            .dot(surface(1).normal_at(ub[0], ub[1]).normalized());
    }

    /// Add the place between two places of the first face where the heights change their sign.
    void add_seed(
        const std::pair<Point, double>& one,
        const std::pair<Point, double>& other,
        std::vector<Place>& found
    ) const {

        const double hu = one.second;
        const double hw = other.second;

        if (std::min(std::abs(hu), std::abs(hw)) < 0.01 * confusion || hu * hw > 0.0)
            return;

        const Point at = one.first + (other.first - one.first) * (hu / (hu - hw));
        Place place;

        if (settle(surface(0).point_at(at[0], at[1]), 0.1 * size, place))
            found.push_back(place);
    }

    /// Return whether heights rise and fall beyond what two faces of one surface may.
    bool passes(const std::vector<std::pair<Point, double>>& places) const {

        const DS& ds = filler.ds;
        const double tight = tight_gap(ds, ds.faces[faces[0]], ds.faces[faces[1]]);
        bool above = false;
        bool below = false;

        for (const std::pair<Point, double>& place : places) {
            above = above || place.second > tight;
            below = below || place.second < -tight;
        }

        return above && below;
    }

    /// Return the heights on a grid over the first face, noting where they change their sign.
    std::vector<std::pair<Point, double>> heights(std::vector<Place>& found) const {

        constexpr int n = 16;
        constexpr double aside = 0.382; // Keeps the grid off the middles of symmetric faces.
        const Region& region = filler.ds.faces[faces[0]].region;
        std::vector<std::pair<Point, double>> places;

        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= n; ++j) {
                const size_t k = places.size();
                const Point uv(
                    region.lo[0] + (region.hi[0] - region.lo[0]) * (i + aside) / (n + 1),
                    region.lo[1] + (region.hi[1] - region.lo[1]) * (j + aside) / (n + 1),
                    0
                );
                places.push_back({uv, height(uv)});

                if (i > 0)
                    add_seed(places[k - n - 1], places[k], found);

                if (j > 0)
                    add_seed(places[k - 1], places[k], found);
            }

        return places;
    }

    /// Return whether the faces pass through each other, looked for on a grid.
    bool pass_through() const {

        std::vector<Place> found;

        return passes(heights(found));
    }

    /// Return places where the faces pass through each other, looked for on a grid.
    std::vector<Place> seeds() const {

        std::vector<Place> found;

        if (!passes(heights(found)))
            found.clear();

        return found;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Pairs of faces
// ═══════════════════════════════════════════════════════════════════════════

/// Finds the sections of one face of each operand.
struct PairSections {
    Filler& filler; // Filler to put them in.
    bop_ff::FaceCache* cache; // What the search keeps of each face.
    std::vector<int>& touching; // Vertices made where faces of any pair touch.
    int fa; // Face of the first operand.
    int fb; // Face of the second operand.
    int ia; // Index of the first face in the data structure.
    int ib; // Index of the second face there.
    size_t first = 0; // Index of the first section of the pair.
    bop_ff::Result r{}; // Sections and touching points found.
    std::vector<int> loop{}; // First piece of each piece's closed chain, -1 in an open one.
    std::map<int, Point> origins{}; // Start of each closed chain that has one.
    std::vector<int> ef{}; // Vertices where an edge of one face crosses the other.
    std::vector<int> missed{}; // Vertices of both faces that lie on no section.

    /// Search along the points a section must pass, false where the search fails.
    bool search(
        const std::vector<Point>& through,
        bop_ff::Result& found,
        std::string& failure
    ) const {

        const DS& ds = filler.ds;

        try {
            found = bop_ff::intersect(
                ds.brep(0),
                fa,
                ds.brep(1),
                fb,
                ds.fuzzy,
                through,
                cache
            );
        } catch (const std::exception& error) {
            failure = error.what();

            return false;
        }

        return true;
    }

    /// Return the first piece of a piece's closed chain, itself in an open one.
    int root(size_t i) const {

        if (loop[i] >= 0)
            return loop[i];

        return static_cast<int>(i);
    }

    /// Return whether a section passes a point inside both faces.
    bool passes_in_both(const bop_ff::Curve& c, const Point& p) const {

        const DS& ds = filler.ds;
        const double t = parameter(
            c.curve,
            p,
            c.curve.domain().first,
            c.curve.domain().second
        );

        return c.curve.point_at(t).distance(p) <= std::max(c.tolerance, 5e-6) + ds.fuzzy &&
            ds.faces[ia].region.state(c.pcurve_a.point_at(t)) >= 0 &&
            ds.faces[ib].region.state(c.pcurve_b.point_at(t)) >= 0;
    }

    /// Find where the chain of a first piece starts.
    void find_origin(size_t i) {

        std::vector<const bop_ff::Curve*> on;

        for (size_t k = i; k < loop.size(); ++k)
            if (root(k) == root(i))
                on.push_back(&r.curves[k]);

        Point origin;

        if (filler.walk_start(
            ia,
            ib,
            on,
            origin
        )) {
            for (const bop_ff::Curve* c : on)
                if (passes_in_both(*c, origin))
                    origins[root(i)] = origin;

            return;
        }

        if (loop[i] < 0 ||
            filler.crosses_seam(
                ia,
                ib,
                r.curves,
                loop,
                loop[i]
            ))
            return;

        if (filler.loop_origin(
            ia,
            ib,
            r.curves,
            loop,
            loop[i],
            origin
        ))
            origins[loop[i]] = origin;
    }

    /// Gather the vertices an edge of either face made where it crosses the other.
    void gather_crossings() {
        for (const std::array<int, 3>& made : filler.ds.ef_vertices) {
            if (made[1] != ia && made[1] != ib)
                continue;

            int other;

            if (made[1] == ia)
                other = ib;
            else
                other = ia;

            if (holds_index(filler.ds.faces[other].edges, made[0]))
                ef.push_back(filler.ds.real(made[2]));
        }
    }

    /// Put the sections found in the filler.
    void put_sections() {

        std::vector<const Point*> starts(r.curves.size(), nullptr);

        for (size_t i = 0; i < r.curves.size(); ++i)
            if (origins.count(root(i)))
                starts[i] = &origins[root(i)];

        filler.make_sections(
            ia,
            ib,
            r.curves,
            starts,
            &ef,
            r.curves.size() == 1
        );
    }

    /// Return whether a section passes one of the vertices missed.
    bool passes_missed(const bop_ff::Curve& c) const {

        for (int v : missed) {
            const double off = foot_on(c.curve, filler.at(v)).distance(filler.at(v));

            if (off <= std::max(filler.tol(v), filler.ds.vertices[v].reach) + c.tolerance +
                filler.ds.fuzzy)
                return true;
        }

        return false;
    }

    /// Walk the sections that pass the vertices missed.
    void walk_missed() {

        std::vector<Point> through;

        for (int v : missed)
            through.push_back(filler.at(v));

        bop_ff::Result again;
        std::string failure;
        search(through, again, failure);
        std::vector<bop_ff::Curve> passing;

        for (bop_ff::Curve& curve : again.curves)
            if (passes_missed(curve))
                passing.push_back(std::move(curve));

        if (!passing.empty()) {
            const std::vector<const Point*> starts(passing.size(), nullptr);
            filler.make_sections(
                ia,
                ib,
                passing,
                starts,
                &ef,
                false
            );
        }

        missed = filler.missed_sections(ia, ib, first);
    }

    /// Return whether the chord between two vertices runs in both faces.
    bool chord_in_faces(int v, int w) const {

        const DS& ds = filler.ds;
        const Point& from = filler.at(v);
        const Vector way = filler.at(w) - from;

        for (int f : {ia, ib}) {
            const Face& face = ds.faces[f];
            const Surface& surface = ds.surface_of(face);

            for (int k = 1; k < 8; ++k) {
                const Point p = from + way * (0.125 * k);
                const std::pair<double, double> uv = surface.closest_parameters(p);
                const double off = surface.point_at(uv.first, uv.second).distance(p);

                if (off > face.tolerance + ds.fuzzy ||
                    face.region.state(Point(uv.first, uv.second, 0)) < 0)
                    return false;
            }
        }

        return true;
    }

    /// Return the crossings both faces hold that no block of both ends at.
    std::vector<int> open_crossings() const {

        const DS& ds = filler.ds;
        std::vector<int> ended;

        for (int b : filler.face_blocks(ds.faces[ia]))
            if (filler.face_has(ds.faces[ib], b))
                add_ends(ds, ds.blocks[b], ended);

        std::vector<int> open;

        for (int v : filler.shared_vertices(ia, ib))
            if (ds.vertices[v].reach > 0.0 && !holds_index(ended, v))
                open.push_back(v);

        return open;
    }

    /// Return the nearest open crossing that a chord in both faces joins to one, -1 for none.
    int chord_partner(const std::vector<int>& open, int v) const {

        int partner = -1;
        double least = 1e300;

        for (int w : open) {
            const double length = filler.at(v).distance(filler.at(w));

            if (w == v || length >= least || length <= filler.tol(v) + filler.tol(w) ||
                !chord_in_faces(v, w))
                continue;

            partner = w;
            least = length;
        }

        return partner;
    }

    /// Return the straight pcurve of a chord over the parameters of the chord.
    static std::shared_ptr<const Curve> chord_pcurve(const Curve& chord, const Surface& surface) {

        const std::pair<double, double> range = chord.domain();
        const Curve foot = project(
            chord,
            range.first,
            range.second,
            surface
        );
        const std::pair<double, double> own = foot.domain();
        NurbsCurve line = NurbsCurve::create(
            false,
            1,
            {foot.point_at(own.first), foot.point_at(own.second)}
        );
        line.set_domain(range.first, range.second);

        return std::make_shared<const Curve>(line);
    }

    /// Make a curve between two vertices a section of the faces.
    void put_between(int v, int w, Section c) {

        DS& ds = filler.ds;
        const std::pair<double, double> range = c.world->domain();
        c.face_a = ia;
        c.face_b = ib;
        c.tolerance = std::max(
            {c.tolerance, ds.faces[ia].tolerance, ds.faces[ib].tolerance, confusion}
        );
        c.reduced = c.tolerance;
        c.paves = {{v, range.first}, {w, range.second}};
        const Filler::PendingSection pending{ds.curves.size(), {true, true}, nullptr, {}};
        ds.curves.push_back(std::move(c));
        std::map<int, double> before;
        filler.block_section(
            pending,
            before,
            {v, w},
            {}
        );
    }

    /// Make the chord between two vertices a section of the faces.
    void put_chord(int v, int w) {

        const DS& ds = filler.ds;
        const Curve chord = Curve::line(filler.at(v), filler.at(w));
        Section c;
        c.world = std::make_shared<const Curve>(chord);
        c.pcurve_a = chord_pcurve(chord, ds.surface_of(ds.faces[ia]));
        c.pcurve_b = chord_pcurve(chord, ds.surface_of(ds.faces[ib]));
        put_between(v, w, std::move(c));
    }

    /// Make a traced crossing a section, cut where it leaves the faces at no vertex.
    void put_traced(const CrossingTrace::Fit& fit) {

        if (fit.ends[0] >= 0 && fit.ends[1] >= 0 && fit.ends[0] != fit.ends[1]) {
            Section c;
            c.world = std::make_shared<const Curve>(fit.world);
            c.pcurve_a = std::make_shared<const Curve>(fit.pcurves[0]);
            c.pcurve_b = std::make_shared<const Curve>(fit.pcurves[1]);
            c.tolerance = fit.off;
            put_between(fit.ends[0], fit.ends[1], std::move(c));

            return;
        }

        std::vector<bop_ff::Curve> curves(1);
        curves[0].curve = fit.world;
        curves[0].pcurve_a = fit.pcurves[0];
        curves[0].pcurve_b = fit.pcurves[1];
        curves[0].tolerance = fit.off;
        curves[0].bound = {fit.ends[0] >= 0, fit.ends[1] >= 0};
        filler.make_sections(
            ia,
            ib,
            curves,
            {nullptr},
            &ef,
            false,
            true
        );
    }

    /// Return the tolerance a traced crossing is held to.
    double trace_tolerance() const {
        return std::max(
            {filler.ds.faces[ia].tolerance, filler.ds.faces[ib].tolerance, 10.0 * confusion}
        );
    }

    /// Trace the sections that crossings on no section ask for.
    void trace_open() {

        const std::vector<int> starts = missed;

        for (int v : starts) {
            if (!holds_index(open_crossings(), v))
                continue;

            CrossingTrace trace{filler, {ia, ib}};
            trace.add_stops(filler.shared_vertices(ia, ib));
            CrossingTrace::Fit fit;

            if (trace.run(v, trace_tolerance(), fit))
                put_traced(fit);
        }

        missed = filler.missed_sections(ia, ib, first);
    }

    /// Return whether one of the traced crossings passes a place.
    static bool traced(const std::vector<CrossingTrace::Fit>& fits, const Point& p, double held) {

        for (const CrossingTrace::Fit& fit : fits)
            if (foot_on(Curve(fit.world), p).distance(p) <= held)
                return true;

        return false;
    }

    /// Trace the sections of faces that run along each other and yet pass through each other.
    void trace_alike() {

        CrossingTrace trace{filler, {ia, ib}};
        trace.add_stops(filler.shared_vertices(ia, ib));
        constexpr size_t tries = 16; // Seeds that may fail before no more are traced.
        const double beside = 0.01 * trace.size;
        std::vector<CrossingTrace::Fit> fits;
        std::vector<Point> lost;

        for (const CrossingTrace::Place& seed : trace.seeds()) {
            if (traced(fits, seed.p, beside))
                continue;

            CrossingTrace::Fit fit;

            if (lost.size() < tries && trace.run_through(seed, trace_tolerance(), fit))
                fits.push_back(fit);
            else
                lost.push_back(seed.p);

            if (fits.size() > 4)
                return;
        }

        for (const Point& p : lost)
            if (!traced(fits, p, beside))
                return;

        for (const CrossingTrace::Fit& fit : fits)
            put_traced(fit);

        missed = filler.missed_sections(ia, ib, first);
    }

    /// Join open crossings in pairs where the way between two is a section too short to walk.
    void bridge_open() {

        const std::vector<int> open = open_crossings();
        std::vector<std::pair<int, int>> chords;

        for (int v : open) {
            const bool corner = on_boundary(filler, ia, v) && on_boundary(filler, ib, v);

            if (corner)
                continue;

            const int w = chord_partner(open, v);

            if (w >= 0 && chord_partner(open, w) == v)
                chords.push_back(std::minmax(v, w));
        }

        std::sort(chords.begin(), chords.end());
        chords.erase(std::unique(chords.begin(), chords.end()), chords.end());

        for (const std::pair<int, int>& chord : chords)
            put_chord(chord.first, chord.second);

        if (!chords.empty())
            missed = filler.missed_sections(ia, ib, first);
    }

    /// Return whether a plane is not tangent to a sphere to the last digit.
    bool parted(const Surface& plane, const Surface& sphere) const {

        const Vector n = plane.z().normalized();
        const double dist = (sphere.origin() - plane.origin()).dot(n);
        const double radius = sphere.radius();

        return !(std::abs(std::abs(dist) - radius) < std::nextafter(radius, 1e308) - radius);
    }

    /// Return whether the faces are a plane and a sphere that do not quite touch.
    bool nearly_touch() const {

        const Surface& a = filler.form(filler.ds.faces[ia], ia);
        const Surface& b = filler.form(filler.ds.faces[ib], ib);

        if (a.kind() == Surface::Kind::Plane && b.kind() == Surface::Kind::Sphere)
            return parted(a, b);

        if (a.kind() == Surface::Kind::Sphere && b.kind() == Surface::Kind::Plane)
            return parted(b, a);

        return false;
    }

    /// Return the vertices on a face, those at the ends of its blocks among them.
    std::vector<int> vertices_on(int f) const {

        const DS& ds = filler.ds;
        std::vector<int> on = filler.face_vertices(ds.faces[f]);

        for (int b : filler.face_blocks(ds.faces[f]))
            add_ends(ds, ds.blocks[b], on);

        return on;
    }

    /// Return the vertex at a point where the faces touch, one made there where none is.
    int touching_vertex(const Point& p, double tolerance) {

        DS& ds = filler.ds;
        std::vector<int> candidates = touching;

        for (int f : {ia, ib}) {
            const std::vector<int> on = vertices_on(f);
            candidates.insert(candidates.end(), on.begin(), on.end());
        }

        for (size_t k = first; k < ds.curves.size(); ++k)
            for (const Pave& pave : ds.curves[k].paves)
                candidates.push_back(ds.real(pave.vertex));

        const int found = filler.find_vertex(candidates, p, tolerance);

        if (found >= 0)
            return found;

        const int v = ds.add_vertex(p, tolerance);
        touching.push_back(v);

        for (int f : {ia, ib})
            for (int b : filler.face_blocks(ds.faces[f]))
                if (cuts_block(filler, ds.blocks[b], v))
                    filler.split_block(b, v);

        return v;
    }

    /// Put a vertex where the faces touch.
    void touch(const bop_ff::Point& p) {

        DS& ds = filler.ds;

        if (nearly_touch())
            return;

        const std::array<int, 2> faces{ia, ib};
        const std::array<int, 2> states{
            ds.faces[ia].region.state(p.uv_a),
            ds.faces[ib].region.state(p.uv_b)
        };

        if (states[0] < 0 || states[1] < 0)
            return;

        const int v = touching_vertex(
            p.point,
            std::max({p.tolerance, ds.faces[ia].tolerance, ds.faces[ib].tolerance, confusion})
        );

        for (int side : {0, 1})
            if (states[side] == 1 && !holds_index(vertices_on(faces[side]), v))
                ds.faces[faces[side]].in_vertices.push_back(v);

        missed.erase(std::remove(missed.begin(), missed.end(), ds.real(v)), missed.end());
    }

    /// Return whether a closed chain passes a vertex made for more than to join its pieces.
    bool has_start(size_t i) const {

        const DS& ds = filler.ds;

        for (size_t k = i; k < loop.size(); ++k)
            for (const Pave& p : ds.curves[first + k].paves)
                if (loop[k] == loop[i] && !ds.vertices[ds.real(p.vertex)].joint)
                    return true;

        return false;
    }

    /// Keep the start of every closed chain that has no other vertex.
    void keep_starts() {

        DS& ds = filler.ds;

        for (size_t i = 0; i < loop.size(); ++i) {
            if (loop[i] != static_cast<int>(i) || origins.count(loop[i]))
                continue;

            const std::vector<Pave>& paves = ds.curves[first + i].paves;

            if (!has_start(i) && !paves.empty())
                ds.vertices[ds.real(paves[0].vertex)].joint = false;
        }
    }

    /// Find the sections and the touching points and put them in the filler.
    void run() {

        DS& ds = filler.ds;
        std::string failure;

        if (!search({}, r, failure)) {
            ds.log.push_back("FF " + failure);

            return;
        }

        ds.record_face_pair(
            ia,
            ib,
            r.same_domain,
            r.alike,
            r.unwalked
        );

        if (r.same_domain) {
            filler.same_domain_in_blocks(ia, ib);
            filler.same_domain_in_blocks(ib, ia);
        }

        loop = filler.loops(r.curves);

        for (size_t i = 0; i < loop.size(); ++i)
            if (root(i) == static_cast<int>(i))
                find_origin(i);

        gather_crossings();
        first = ds.curves.size();
        put_sections();
        missed = filler.missed_sections(ia, ib, first);

        if (!missed.empty())
            walk_missed();

        if (r.alike && !r.same_domain && r.curves.empty())
            trace_alike();

        if (!r.same_domain)
            bridge_open();

        if (!r.same_domain && !missed.empty())
            trace_open();

        if (r.certified)
            for (const bop_ff::Point& p : r.points)
                touch(p);

        if (!missed.empty())
            ds.log.push_back(
                "FF incomplete: " + std::to_string(missed.size()) + " edge crossings on no section"
            );

        filler.join_pieces(ia, ib, first);
        keep_starts();
    }
};

}

void Filler::perform_ff() {

    const std::shared_ptr<bop_ff::FaceCache> cache = bop_ff::make_cache(ds.brep(0), ds.brep(1));
    std::vector<int> hits;
    std::vector<int> touching;

    for (int fa : act_f[0]) {
        const int ia = ds.face_offset[0] + fa;
        hits.clear();
        f_bvh[1].query_box(
            ds.faces[ia].box.lo,
            ds.faces[ia].box.hi,
            ds.fuzzy,
            Collect{hits}
        );
        std::sort(hits.begin(), hits.end());

        for (int fb : hits) {
            const int ib = ds.face_offset[1] + fb;

            if (ds.faces[ia].box.overlaps(ds.faces[ib].box, ds.fuzzy))
                PairSections{*this, cache.get(), touching, fa, fb, ia, ib}.run();
        }
    }

    for (const std::pair<int, int>& ends : micro)
        ds.merge({ends.first, ends.second});
}

// ═══════════════════════════════════════════════════════════════════════════
// Joints and missed sections
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// A search for a block that runs along two pieces of a section and their joint.
struct JointSpan {
    const Filler& filler; // Filler that holds the pieces.
    size_t first; // Index of the first section of the pair of faces.
    int s; // First piece.
    int k; // Second piece.
    int joint; // Vertex where they meet.

    /// Return whether a block runs along both pieces.
    bool along(const PaveBlock& old) const {

        const DS& ds = filler.ds;
        const PaveBlock& one = ds.blocks[s];
        const PaveBlock& two = ds.blocks[k];
        const double reach = ds.curves[one.curve].tolerance + ds.curves[two.curve].tolerance +
            ds.block_tolerance(old) + ds.fuzzy + 2.0 * filler.tol(joint);

        for (double t : {0.25, 0.5, 0.75}) {
            const Point p = ds.block_point(old, t);

            if (!filler.on_block(old, ds.block_point(one, t), reach) ||
                !filler.on_block(old, ds.block_point(two, t), reach))
                return false;

            if (!filler.on_block(one, p, reach) && !filler.on_block(two, p, reach))
                return false;
        }

        return filler.on_block(old, filler.at(joint), reach);
    }

    /// Return whether a block between the far ends stands for both pieces.
    bool stands(int b) const {

        const DS& ds = filler.ds;
        const PaveBlock& old = ds.blocks[b];

        if (b == s || b == k || old.curve >= static_cast<int>(first) || ds.degenerated(old))
            return false;

        const std::pair<int, int> ends = std::minmax(
            ds.real(ds.blocks[s].first.vertex),
            ds.real(ds.blocks[k].last.vertex)
        );

        return filler.key(old) == ends && along(old);
    }

    /// Return the block of either face that stands for both pieces, -1 for none.
    int find(int ia, int ib) const {

        for (int f : {ia, ib})
            for (int b : filler.face_blocks(filler.ds.faces[f]))
                if (stands(b))
                    return b;

        return -1;
    }
};

}

void Filler::join_pieces(int ia, int ib, size_t first) {

    std::vector<int> pieces;

    for (int b : ds.faces[ia].sc_blocks)
        if (ds.blocks[b].curve >= static_cast<int>(first) && holds_index(ds.faces[ib].sc_blocks, b))
            pieces.push_back(b);

    for (int s : pieces)
        for (int k : pieces) {
            const int joint = ds.real(ds.blocks[s].last.vertex);

            if (s == k || !ds.vertices[joint].joint || ds.real(ds.blocks[k].first.vertex) != joint)
                continue;

            if (!face_has(ds.faces[ia], s) || !face_has(ds.faces[ia], k))
                continue;

            const int found = JointSpan{*this, first, s, k, joint}.find(ia, ib);

            if (found < 0)
                continue;

            for (int f : {ia, ib}) {
                drop_section(ds, f, s);
                drop_section(ds, f, k);
                add_section(*this, f, found);
            }
        }
}

bool Filler::beside_pave(size_t first, int v) const {

    for (size_t k = first; k < ds.curves.size(); ++k)
        for (const Pave& pave : ds.curves[k].paves)
            if (at(pave.vertex).distance(at(v)) <= tol(v) + ds.curves[k].tolerance)
                return true;

    return false;
}

std::vector<int> Filler::shared_vertices(int ia, int ib) const {

    std::vector<int> va = face_vertices(ds.faces[ia]);
    std::vector<int> vb = face_vertices(ds.faces[ib]);
    std::vector<int> both;
    sort_once(va);
    sort_once(vb);
    std::set_intersection(
        va.begin(),
        va.end(),
        vb.begin(),
        vb.end(),
        std::back_inserter(both)
    );

    return both;
}

std::vector<int> Filler::missed_sections(int ia, int ib, size_t first) {

    const std::vector<int> both = shared_vertices(ia, ib);
    std::vector<int> used;

    for (size_t k = first; k < ds.curves.size(); ++k)
        for (const Pave& p : ds.curves[k].paves)
            used.push_back(ds.real(p.vertex));

    for (int b : face_blocks(ds.faces[ia]))
        if (face_has(ds.faces[ib], b))
            add_ends(ds, ds.blocks[b], used);

    std::vector<int> missed;

    for (int v : both) {
        if (!(ds.vertices[v].reach > 0.0) || holds_index(used, v))
            continue;

        const bool corner = on_boundary(*this, ia, v) && on_boundary(*this, ib, v);

        if (!corner && !beside_pave(first, v))
            missed.push_back(v);
    }

    return missed;
}

// ═══════════════════════════════════════════════════════════════════════════
// Faces on one surface
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Return where a point on a shared surface lies in a face, -1 when off the target surface.
int foot_state(
    const Face& f,
    const Surface& s,
    const Surface& own,
    const Point& p,
    double edge_tolerance,
    double fuzzy
) {

    const std::pair<double, double> uv = s.closest_parameters(p);
    const std::pair<double, double> own_uv = own.closest_parameters(p);
    const double gap = s.point_at(uv.first, uv.second).distance(p);
    const double own_gap = own.point_at(own_uv.first, own_uv.second).distance(p);

    if (gap > own_gap + edge_tolerance + f.tolerance + fuzzy)
        return -1;

    return f.region.state(Point(uv.first, uv.second, 0));
}

}

namespace {

/// Bisect [in, out] along curve c to find where foot_state changes sign.
Point bisect_bound_crossing(
    const Face& f,
    const Surface& s,
    const Surface& own,
    const Curve& c,
    double edge_tolerance,
    double fuzzy,
    double in,
    double out
) {

    for (int k = 0; k < 50 && in != out; ++k) {
        const double m = 0.5 * (in + out);
        const int state = foot_state(
            f,
            s,
            own,
            c.point_at(m),
            edge_tolerance,
            fuzzy
        );

        if (state >= 0)
            in = m;

        if (state <= 0)
            out = m;
    }

    return c.point_at(0.5 * (in + out));
}

}

bool Filler::find_bound_crossing(
    const Face& f,
    const Surface& s,
    const Surface& own,
    const Curve& c,
    double edge_tolerance,
    const PaveBlock& block,
    Point& crossing
) const {

    const int n = 8;
    double in = 0.0;
    double out = 0.0;
    bool crossed = false;
    int previous = foot_state(
        f,
        s,
        own,
        c.point_at(block.first.t),
        edge_tolerance,
        ds.fuzzy
    );

    for (int i = 1; i <= n && !crossed; ++i) {
        const double before = block.first.t + (block.last.t - block.first.t) * (i - 1) / n;
        const double t = block.first.t + (block.last.t - block.first.t) * i / n;
        const int current = foot_state(
            f,
            s,
            own,
            c.point_at(t),
            edge_tolerance,
            ds.fuzzy
        );
        crossed = previous * current < 0 || (current == 0 && previous != 0);
        in = t;
        out = before;

        if (current == 0)
            out = t;
        else if (current < 0) {
            in = before;
            out = t;
        }
        previous = current;
    }

    if (!crossed)
        return false;

    crossing = bisect_bound_crossing(
        f,
        s,
        own,
        c,
        edge_tolerance,
        ds.fuzzy,
        in,
        out
    );

    return true;
}

namespace {

/// Return the block of a face's bounds nearest to a point, -1 for none.
int nearest_bound(const Filler& filler, const Face& f, const Point& p) {

    int bound = -1;
    double nearest_off = 1e300;

    for (int e : f.edges)
        for (int k : filler.ds.edges[e].blocks) {
            const double off = filler.off_block(filler.ds.blocks[k], p, nearest_off);

            if (off < nearest_off) {
                nearest_off = off;
                bound = k;
            }
        }

    return bound;
}

}

void Filler::cut_at_bound(
    int target,
    int source,
    int e,
    int b
) {

    const Face& f = ds.faces[target];
    const Surface& s = ds.surface_of(f);
    const Surface& own = ds.surface_of(ds.faces[source]);
    const PaveBlock block = ds.blocks[b];
    Point p;

    if (!find_bound_crossing(
        f,
        s,
        own,
        ds.curve_of(ds.edges[e]),
        ds.edges[e].tolerance,
        block,
        p
    ))
        return;

    const int bound = nearest_bound(*this, f, p);

    if (bound < 0)
        return;

    const Edge& bound_edge = ds.edges[ds.blocks[bound].edge];
    const Point q = nearest(bound_edge, p);
    const std::pair<double, double> own_uv = own.closest_parameters(p);
    const std::pair<double, double> bound_uv = s.closest_parameters(q);
    const double own_gap = own.point_at(own_uv.first, own_uv.second).distance(p);
    const double bound_gap = s.point_at(bound_uv.first, bound_uv.second).distance(q);
    const double reach = own_gap + bound_gap + ds.edges[e].tolerance + bound_edge.tolerance +
        f.tolerance + ds.faces[source].tolerance + ds.fuzzy;

    if (p.distance(q) > 2.0 * reach)
        return;

    const Point middle = p + (q - p) * 0.5;
    const double tolerance = 0.5 * p.distance(q) +
        std::max(ds.edges[e].tolerance, bound_edge.tolerance) + ds.fuzzy;
    std::vector<int> candidates = face_vertices(f);
    const std::vector<int> own_vertices = edge_vertices(e);
    candidates.insert(candidates.end(), own_vertices.begin(), own_vertices.end());
    int v = find_vertex(candidates, middle, tolerance);

    if (v < 0)
        v = ds.add_vertex(middle, tolerance);
    else
        grow(v, std::max(at(v).distance(p), at(v).distance(q)) + ds.fuzzy);

    for (int k : {b, bound}) {
        const PaveBlock& x = ds.blocks[k];

        if (ds.real(x.first.vertex) != v && ds.real(x.last.vertex) != v &&
            !touches_end(*this, x, v))
            split_block(k, v);
    }
}

void Filler::same_domain_in_blocks(int target, int source) {

    Face& f = ds.faces[target];
    const Surface& s = ds.surface_of(f);
    const Surface& own = ds.surface_of(ds.faces[source]);

    for (int e : ds.faces[source].edges) {
        if (ds.edges[e].degenerated)
            continue;

        for (size_t i = 0; i < ds.edges[e].blocks.size(); ++i) {
            const int b = ds.edges[e].blocks[i];

            if (face_has(f, b))
                continue;

            cut_at_bound(
                target,
                source,
                e,
                b
            );
            const Edge& edge = ds.edges[e];
            const PaveBlock& block = ds.blocks[b];
            const Point mid = ds.block_point(block, 0.5);

            if (foot_state(
                f,
                s,
                own,
                mid,
                edge.tolerance,
                ds.fuzzy
            ) != 1)
                continue;

            f.in_blocks.push_back(b);
            ds.pcurves[{b, target}] = owned(project(
                ds.curve_of(edge),
                block.first.t,
                block.last.t,
                s,
                ds.poles(block, target)
            ));
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Closed sections
// ═══════════════════════════════════════════════════════════════════════════
std::vector<int> Filler::loops(const std::vector<bop_ff::Curve>& curves) const {

    const size_t n = curves.size();
    std::vector<Point> ends;
    std::vector<double> reach;

    for (const bop_ff::Curve& c : curves)
        for (double t : {c.curve.domain().first, c.curve.domain().second}) {
            ends.push_back(c.curve.point_at(t));
            reach.push_back(std::max(c.tolerance, confusion));
        }

    Groups nodes(2 * n);
    Groups pieces(n);

    for (size_t i = 0; i < 2 * n; ++i)
        for (size_t j = i + 1; j < 2 * n; ++j)
            if (ends[i].distance(ends[j]) <= reach[i] + reach[j] + ds.fuzzy) {
                const int a = nodes.root(static_cast<int>(i));
                const int b = nodes.root(static_cast<int>(j));
                const int x = pieces.root(static_cast<int>(i / 2));
                const int y = pieces.root(static_cast<int>(j / 2));
                nodes.join(std::max(a, b), std::min(a, b));
                pieces.join(std::max(x, y), std::min(x, y));
            }

    std::vector<int> degree(2 * n, 0);

    for (size_t i = 0; i < 2 * n; ++i)
        ++degree[nodes.root(static_cast<int>(i))];

    std::vector<bool> open(n, false);

    for (size_t i = 0; i < 2 * n; ++i)
        if (degree[nodes.root(static_cast<int>(i))] != 2)
            open[pieces.root(static_cast<int>(i / 2))] = true;

    std::vector<int> result(n, -1);

    for (size_t i = 0; i < n; ++i)
        if (!open[pieces.root(static_cast<int>(i))])
            result[i] = pieces.root(static_cast<int>(i));

    return result;
}

namespace {

/// Return whether a kind of surface is a sphere, a cylinder or a cone.
bool is_round(Surface::Kind k) {
    return k == Surface::Kind::Sphere || k == Surface::Kind::Cylinder || k == Surface::Kind::Cone;
}

/// Return whether a face goes round a period of its surface or has a seam.
bool goes_round(const Face& f, bool elementary) {

    const Region& region = f.region;
    double share;

    if (elementary)
        share = 1.0 - 1e-9;
    else
        share = 0.9;

    for (int d : {0, 1})
        if (region.period[d] > 0.0 && region.hi[d] - region.lo[d] > share * region.period[d])
            return true;

    return !f.seams.empty();
}

/// Find the sphere, cylinder or cone a surface is, false where the search fails.
bool round_form(
    const Surface& s,
    const NurbsSurface& patch,
    double tolerance,
    nurbs_implicit::Implicit& form
) {

    if (!is_round(s.kind())) {
        try {
            form = nurbs_implicit::recognize(patch, tolerance);
        } catch (const std::exception&) {
            return false;
        }

        return true;
    }

    form.kind = 4;

    if (s.kind() == Surface::Kind::Sphere)
        form.kind = 2;
    else if (s.kind() == Surface::Kind::Cylinder)
        form.kind = 3;

    form.point = {s.origin()[0], s.origin()[1], s.origin()[2]};
    form.axis = {s.z()[0], s.z()[1], s.z()[2]};
    form.radius = s.radius();

    return true;
}

/// Return whether an axis points against the rulings of a freeform cylinder or cone.
bool against_rulings(const NurbsSurface& s, const Vector& axis) {

    if (s.degree(0) == 1) {
        const double v = 0.5 * (s.domain(1).first + s.domain(1).second);
        const Point p0 = s.point_at(s.domain(0).first, v);
        const Point p1 = s.point_at(s.domain(0).second, v);

        return axis.dot(Vector(p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2])) < 0;
    }

    const double u = 0.5 * (s.domain(0).first + s.domain(0).second);
    const Point p0 = s.point_at(u, s.domain(1).first);
    const Point p1 = s.point_at(u, s.domain(1).second);

    return axis.dot(Vector(p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2])) < 0;
}

/// Find where a plane face starts to cut a round one, false where they are not such faces.
bool conic_start(
    const DS& ds,
    int flat,
    int other,
    const Point& fallback,
    Point& origin
) {

    const Surface& plane = ds.face_surface(ds.faces[flat]);
    const Surface& round = ds.face_surface(ds.faces[other]);
    Point o = plane.origin();
    Vector a = plane.x();
    Vector b = plane.y();

    if (plane.kind() != Surface::Kind::Plane &&
        !affine_patch(
            plane.nurbs(),
            o,
            a,
            b
        ))
        return false;

    const NurbsSurface& patch = round.nurbs();
    const bool elementary = is_round(round.kind());
    nurbs_implicit::Implicit form;

    if (goes_round(ds.faces[other], elementary) ||
        !round_form(
            round,
            patch,
            std::max(ds.faces[other].tolerance, confusion),
            form
        ))
        return false;

    Vector n = a.cross(b);

    if (plane.kind() == Surface::Kind::Plane)
        n = plane.z();

    Vector axis(form.axis[0], form.axis[1], form.axis[2]);

    if (!elementary && (form.kind == 3 || form.kind == 4) && against_rulings(patch, axis))
        axis *= -1.0;

    const Point centre(form.point[0], form.point[1], form.point[2]);

    return conic_origin(
        o,
        n,
        form.kind,
        centre,
        axis,
        form.radius,
        fallback,
        origin
    );
}

}

bool Filler::loop_origin(
    int ia,
    int ib,
    const std::vector<bop_ff::Curve>& curves,
    const std::vector<int>& loop,
    int chain,
    Point& origin
) const {

    const Point fallback = curves[chain].curve.point_at(curves[chain].curve.domain().first);

    for (int flat : {ia, ib}) {
        int other;

        if (flat == ia)
            other = ib;
        else
            other = ia;

        if (!conic_start(
            ds,
            flat,
            other,
            fallback,
            origin
        ))
            continue;

        for (size_t i = 0; i < curves.size(); ++i) {
            if (loop[i] != chain)
                continue;

            const bop_ff::Curve& c = curves[i];
            const double t = parameter(
                c.curve,
                origin,
                c.curve.domain().first,
                c.curve.domain().second
            );

            if (c.curve.point_at(t).distance(origin) <=
                std::max(c.tolerance, confusion) + ds.fuzzy &&
                ds.faces[ia].region.state(c.pcurve_a.point_at(t)) >= 0 &&
                ds.faces[ib].region.state(c.pcurve_b.point_at(t)) >= 0)
                return true;
        }
    }

    return false;
}

namespace {

/// Return whether a kind of surface is a plane or a quadric.
bool is_quadric(Surface::Kind k) {
    return k >= Surface::Kind::Plane && k <= Surface::Kind::Sphere;
}

/// Searches a freeform face for the place where a walk along a quadric starts.
struct FreeformWalk {
    const Surface& s; // Freeform surface.
    const Surface& q; // Quadric.
    const std::vector<const bop_ff::Curve*>& on; // Pieces of the closed section.
    double fuzzy; // Fuzzy tolerance of the boolean.
    bool swapped; // Whether the freeform face is the second one.
    std::array<double, 2> lo; // Lower corner of the freeform face's parameters.
    std::array<double, 2> hi; // Upper corner of them.
    std::array<double, 2> size{hi[0] - lo[0], hi[1] - lo[1]}; // Their extent.
    Vector slope{}; // Slope of the gap at the last place asked.
    std::vector<Point> rest{}; // Points of the section the pieces leave out.

    /// Return the gap between the surfaces at parameters of the freeform one and keep its slope.
    double gap(const std::array<double, 2>& x) {

        const std::vector<Vector> d = s.evaluate(x[0], x[1], 1);
        const Point p(d[0][0], d[0][1], d[0][2]);
        const std::pair<double, double> uv = q.closest_parameters(p);
        const double u = uv.first;
        const double v = uv.second;
        const Vector normal = q.normal_at(u, v).normalized();
        slope = Vector(d[2].dot(normal), d[1].dot(normal), 0.0);

        return (p - q.point_at(u, v)).dot(normal);
    }

    /// Return a place of a piece in the freeform face's parameters, each from 0 to 1.
    Vector unit(const bop_ff::Curve& c, double t) const {

        Point uv = c.pcurve_a.point_at(t);

        if (swapped)
            uv = c.pcurve_b.point_at(t);

        return Vector((uv[0] - lo[0]) / size[0], (uv[1] - lo[1]) / size[1], 0.0);
    }

    /// Return whether a piece ends on the bounds of the freeform face's parameters.
    bool ends_on_bound() const {

        for (const bop_ff::Curve* c : on)
            for (double t : {c->curve.domain().first, c->curve.domain().second}) {
                const Vector x = unit(*c, t);

                if (std::min({x[0], x[1], 1.0 - x[0], 1.0 - x[1]}) < 1e-4)
                    return true;
            }

        return false;
    }

    /// Follow a section from the end of its one piece round to the start, false where it leaves.
    bool follow_round() {

        const Curve& w = on[0]->curve;
        const std::pair<double, double> t_range = w.domain();
        const double t0 = t_range.first;
        const double t1 = t_range.second;

        if (on.size() != 1 ||
            !(w.point_at(t0).distance(w.point_at(t1)) > std::max(on[0]->tolerance, confusion)))
            return true;

        const Vector goal = unit(*on[0], t0);
        Vector x = unit(*on[0], t1);
        Vector ahead = x - unit(*on[0], t1 - 1e-3 * (t1 - t0));

        while (rest.size() <= 1000) {
            const double g = gap({lo[0] + x[0] * size[0], lo[1] + x[1] * size[1]});
            const Vector down(slope[0] * size[0], slope[1] * size[1], 0.0);
            const Vector along = Vector(-down[1], down[0], 0.0).normalized();

            if (along.dot(ahead) < 0.0)
                ahead = along * -1.0;
            else
                ahead = along;

            x = x + ahead * 0.01 - down * (g / std::max(down.dot(down), 1e-300));

            if (std::min(x[0], x[1]) < 0.0 || std::max(x[0], x[1]) > 1.0 ||
                !std::isfinite(x[0] + x[1]))
                return false;

            rest.push_back(s.point_at(lo[0] + x[0] * size[0], lo[1] + x[1] * size[1]));

            if ((x - goal).magnitude() < 0.01)
                return true;
        }

        return false;
    }

    /// Return whether a point lies on the section.
    bool holds(const Point& p) const {

        for (const bop_ff::Curve* c : on)
            if (foot_on(c->curve, p).distance(p) <= std::max(c->tolerance, 5e-6) + fuzzy)
                return true;

        for (size_t k = 1; k < rest.size(); ++k)
            if (p.distance(rest[k - 1]) + p.distance(rest[k]) <=
                1.05 * rest[k - 1].distance(rest[k]))
                return true;

        return false;
    }
};

/// One step of a descent to where the gap of a walk vanishes.
struct DescentStep {
    FreeformWalk& walk; // Walk that measures the gap.
    std::array<double, 2> from; // Place the step starts at.
    std::array<double, 2> a; // Lower bound of the places allowed.
    std::array<double, 2> b; // Upper bound of them.
    std::array<double, 2> step{}; // Step to where the gap would vanish.
    double over = 1.0; // Factor by which that is too long.

    /// Set the step from the gap and its slope, false where the gap has no slope.
    bool aim(double g) {

        const double size = walk.slope.dot(walk.slope);

        if (size <= 0.0)
            return false;

        step = {-g * walk.slope[0] / size, -g * walk.slope[1] / size};
        const double wide = std::abs(step[0]) * 4.0 / (b[0] - a[0]);
        const double high = std::abs(step[1]) * 4.0 / (b[1] - a[1]);
        over = std::max({1.0, wide, high});

        return true;
    }

    /// Return the place a number of steps along.
    std::array<double, 2> along(double k) const {
        return {
            std::clamp(from[0] + k * step[0] / over, a[0], b[0]),
            std::clamp(from[1] + k * step[1] / over, a[1], b[1])
        };
    }

    /// Return how fast the square of the gap changes along the step.
    double fall(double value) const {
        return value * (walk.slope[0] * step[0] + walk.slope[1] * step[1]) / over;
    }

    /// Return the number of steps to where the gap is least.
    double length(double before) {

        double g = before;
        double k0 = 0.0;
        double k1 = 1.0;
        double d0 = fall(g);
        double h = walk.gap(along(k1));
        double d1 = fall(h);
        double more = 1.0;

        while (h * h > 0.005 * before * before && d1 < 0.0 && std::abs(h) < std::abs(g) &&
            k1 < 1e3) {
            k0 = k1;
            g = h;
            d0 = d1;
            k1 += more;
            h = walk.gap(along(k1));
            d1 = fall(h);
            more *= 1.7;
        }

        if (std::abs(h) < std::abs(g))
            return k1;

        const bool once = k0 == 0.0 && d1 > 0.0;
        double k = 0.5 * (k0 + k1);

        if (once)
            k = d0 / (d0 - d1);

        h = walk.gap(along(k));

        for (int cut = 0; cut < 50 && !(once && h * h <= 0.2 * g * g); ++cut) {
            if (fall(h) < 0.0)
                k0 = k;
            else
                k1 = k;

            k = 0.5 * (k0 + k1);
            h = walk.gap(along(k));
        }

        return k;
    }
};

/// Bring a place to where the surfaces of a walk meet, false where it does not get there.
bool descend(FreeformWalk& walk, const std::array<double, 2>& reach, std::array<double, 2>& x) {

    std::array<double, 2> a;
    std::array<double, 2> b;

    for (int d = 0; d < 2; ++d) {
        a[d] = std::max(walk.lo[d] + 0.01 * reach[d], x[d] - reach[d]);
        b[d] = std::min(walk.hi[d] - 0.01 * reach[d], x[d] + reach[d]);
    }

    double g = walk.gap(x);

    if (g * g >
        3.0 * std::pow(walk.s.point_at(a[0], a[1]).distance(walk.s.point_at(b[0], b[1])), 2))
        return false;

    for (int it = 0; it < 100 && std::abs(g) > 1e-9; ++it) {
        DescentStep next{walk, x, a, b};
        const double before = g;

        if (!next.aim(g))
            break;

        x = next.along(next.length(g));
        g = walk.gap(x);

        if (g * g > 0.95 * before * before)
            break;
    }

    return !(std::abs(g) > confusion);
}

/// Find the first place of a grid that descends onto the section, false for none.
bool find_start(FreeformWalk& walk, int n, Point& start) {

    const std::array<double, 2> cell{
        (walk.hi[0] - walk.lo[0]) / (n + 1),
        (walk.hi[1] - walk.lo[1]) / (n + 1)
    };
    const std::array<double, 2> reach{
        2.0 * (walk.hi[0] - walk.lo[0]) / n,
        2.0 * (walk.hi[1] - walk.lo[1]) / n
    };

    for (int i = 0; i < n * n; ++i) {
        std::array<double, 2> x{
            walk.lo[0] + (1 + i % n) * cell[0],
            walk.lo[1] + (1 + i / n) * cell[1]
        };

        if (!descend(walk, reach, x))
            continue;

        start = walk.s.point_at(x[0], x[1]);

        if (walk.holds(start))
            return true;
    }

    return false;
}

}

bool Filler::walk_start(
    int ia,
    int ib,
    const std::vector<const bop_ff::Curve*>& on,
    Point& start
) const {

    const bool swapped = is_quadric(ds.face_surface(ds.faces[ia]).kind());
    int freeform;

    if (swapped)
        freeform = ib;
    else
        freeform = ia;

    int quadric;

    if (swapped)
        quadric = ia;
    else
        quadric = ib;

    const Face& f = ds.faces[freeform];
    const Surface& s = ds.face_surface(f);
    const Surface& q = ds.face_surface(ds.faces[quadric]);

    if (!is_quadric(q.kind()) || is_quadric(s.kind()) || s.kind() == Surface::Kind::Torus ||
        !f.seams.empty())
        return false;

    FreeformWalk walk{s, q, on, ds.fuzzy, swapped, f.region.lo, f.region.hi};

    if (walk.ends_on_bound() || !walk.follow_round())
        return false;

    int n;

    if (s.kind() == Surface::Kind::Nurbs)
        n = 10;
    else
        n = 15;

    return find_start(walk, n, start);
}

namespace {

/// Return whether a section meets a seam, or ends on it.
bool meets_seam(const Filler& filler, const Edge& seam, const bop_ff::Curve& c) {

    const DS& ds = filler.ds;
    const double reach = seam.tolerance + c.tolerance + ds.fuzzy;

    for (double t : {c.curve.domain().first, c.curve.domain().second}) {
        const Point p = c.curve.point_at(t);

        if (filler.nearest(seam, p).distance(p) <= reach)
            return true;
    }

    try {
        const NurbsCurve& a = ds.curve_of(seam).nurbs();
        const NurbsCurve& b = c.curve.nurbs();

        return nurbs_spans_overlap(a, b, reach) &&
            !curve_intersection::intersect(a, b, reach).points.empty();
    } catch (const std::exception&) {
        return false;
    }
}

}

bool Filler::crosses_seam(
    int ia,
    int ib,
    const std::vector<bop_ff::Curve>& curves,
    const std::vector<int>& loop,
    int chain
) const {

    for (int f : {ia, ib})
        for (int e : ds.faces[f].seams)
            for (size_t i = 0; i < curves.size(); ++i)
                if (loop[i] == chain && !ds.edges[e].degenerated &&
                    meets_seam(*this, ds.edges[e], curves[i]))
                    return true;

    return false;
}

std::vector<int> Filler::bound_vertices(
    const std::vector<SectionBound>& bounds,
    size_t from,
    size_t to
) {

    std::vector<int> out;

    for (size_t k = from; k < to; ++k)
        if (out.empty() || out.back() != bounds[k].pave.vertex)
            out.push_back(bounds[k].pave.vertex);

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// Vertices on sections
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// A test whether a list holds the vertex another was merged into.
struct HeldVertex {
    const DS& ds; // Data structure of the vertices.
    const std::vector<int>& list; // The list.

    /// Return whether the list holds it.
    bool operator()(int v) const {
        return holds_index(list, ds.real(v));
    }
};

/// Return the number of vertices that came with the operands.
int source_count(const DS& ds) {
    return ds.vertex_offset[1] + ds.brep(1).vertex_count();
}

}

std::vector<int> Filler::section_candidates(
    int ia,
    int ib,
    const std::vector<int>* ef,
    std::array<std::vector<int>, 2>& both
) const {

    const std::array<int, 2> faces{ia, ib};
    std::vector<int> candidates;

    for (int side : {0, 1}) {
        const Face& face = ds.faces[faces[side]];
        std::vector<int>& more = both[side];
        more = face_vertices(face);

        for (int b : face_blocks(face))
            add_ends(ds, ds.blocks[b], more);

        std::sort(more.begin(), more.end());
        candidates.insert(candidates.end(), more.begin(), more.end());
    }

    sort_once(candidates);

    if (ef && !ef->empty()) {
        const std::vector<int>::iterator made = std::lower_bound(
            candidates.begin(),
            candidates.end(),
            source_count(ds)
        );
        std::stable_partition(made, candidates.end(), HeldVertex{ds, *ef});
    }

    return candidates;
}

double Filler::resolution(const Curve& w, double distance) {

    const std::pair<double, double> t_range = w.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    double speed = 1e-300;

    for (int k = 0; k <= 32; ++k)
        speed = std::max(speed, w.evaluate(t0 + (t1 - t0) * k / 32, 1)[1].magnitude());

    return distance / speed;
}

namespace {

/// Puts the vertices of two faces on a section of theirs.
struct SectionPaver {
    Filler& filler; // Filler that holds the vertices.
    Filler::PendingSection& ps; // Section being put together.
    const std::array<std::vector<int>, 2>& both; // Vertices of each face.
    const std::vector<int>* ef; // Vertices where an edge of one face crosses the other.
    std::map<int, double>& before; // Tolerances the vertices had.
    Section& c; // The section curve.
    double t0; // Start of its range.
    double t1; // End of its range.
    bool closed; // Whether it closes.
    Box box; // Its box.

    /// Return whether a ball about a vertex reaches the box of the section.
    bool reaches_box(int v, double radius) const {

        Box ball;
        ball.add(filler.at(v), radius);

        return ball.overlaps(box);
    }

    /// Put a vertex on the section at a parameter, on both ends where it closes a loop there.
    void put(
        int v,
        double t,
        double d,
        double held_v
    ) {

        const double fuzzy = filler.ds.fuzzy;
        const double held = std::max({
            held_v,
            d,
            filler.extended_reach(
                v,
                c.face_a,
                c.face_b,
                0
            )
        }) +
            c.tolerance + fuzzy;
        const bool over_bound = closed && filler.section_leaves_vertex(*c.world, v, held) &&
            filler.at(v).distance(c.world->point_at(t0)) <= std::max(held_v, d) + c.tolerance;

        if (over_bound) {
            c.paves.push_back({v, t0});
            c.paves.push_back({v, t1});
        } else {
            c.paves.push_back({v, t});
        }
    }

    /// Return whether the faces let a vertex on the section, given the tolerance it had.
    bool allowed(int v, bool in_ef, double held_v) const {

        if (std::binary_search(both[0].begin(), both[0].end(), v) &&
            std::binary_search(both[1].begin(), both[1].end(), v))
            return true;

        if (v < source_count(filler.ds))
            return false;

        return in_ef || reaches_box(v, held_v + confusion + filler.ds.fuzzy);
    }

    /// Return whether a vertex reaches a point of the section at a distance.
    bool reaches(
        int v,
        int mode,
        double limit,
        double held_v,
        const Point& foot,
        double d
    ) const {
        return !(d > limit) &&
            filler.extent_covers(
                v,
                c.face_a,
                c.face_b,
                mode,
                foot,
                c.tolerance,
                held_v
            );
    }

    /// Put a vertex on the section where it reaches it.
    void add(int v) {

        const DS& ds = filler.ds;
        const int rv = ds.real(v);

        if (has_vertex(ds, c.paves, rv))
            return;

        const bool in_ef = ef && holds_index(*ef, rv);
        int mode;

        if (in_ef)
            mode = 2;
        else
            mode = 1;

        const double held_v = filler.held_tol(before, v);

        if (!allowed(v, in_ef, held_v))
            return;

        const double extended = filler.extended_reach(
            v,
            c.face_a,
            c.face_b,
            mode
        );
        const double limit = 2.0 * (std::max(held_v, extended) + c.tolerance + ds.fuzzy);

        if (reaches_box(v, limit))
            place(
                v,
                mode,
                limit,
                held_v
            );
    }

    /// Put a vertex at its foot on the section, or make it a twin of the one there.
    void place(
        int v,
        int mode,
        double limit,
        double held_v
    ) {

        const DS& ds = filler.ds;
        const int rv = ds.real(v);
        const double t = parameter(
            *c.world,
            filler.at(v),
            t0,
            t1
        );
        const Point foot = c.world->point_at(t);
        const double d = foot.distance(filler.at(v));
        const double base = filler.held_tol(filler.ff_held, rv, held_v);

        if (!reaches(
            v,
            mode,
            limit,
            held_v,
            foot,
            d
        ))
            return;

        double ball;

        if (d > 2.0 * (base + c.tolerance + ds.fuzzy))
            ball = d;
        else
            ball = held_v;

        const double step = Filler::resolution(*c.world, std::max(c.tolerance, ball));
        const Pave* taken = pave_near(c.paves, t, step);
        before.emplace(rv, filler.tol(v));

        if (taken) {
            ps.twins.push_back({ds.real(taken->vertex), v});

            return;
        }

        filler.grow(v, d);
        put(
            v,
            t,
            d,
            held_v
        );
    }
};

}

void Filler::put_curve_paves(
    PendingSection& ps,
    const std::vector<int>& candidates,
    const std::array<std::vector<int>, 2>& both,
    const std::vector<int>* ef,
    std::map<int, double>& before
) {

    Section& c = ds.curves[ps.curve];
    const Curve& w = *c.world;
    const std::pair<double, double> t_range = w.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    const bool closed = w.point_at(t0).distance(w.point_at(t1)) <= c.tolerance;
    SectionPaver paver{
        *this,
        ps,
        both,
        ef,
        before,
        c,
        t0,
        t1,
        closed,
        curve_box(
            w,
            t0,
            t1,
            c.tolerance
        )
    };

    for (int v : candidates)
        paver.add(v);
}

namespace {

/// Return whether a surface is a freeform one, a revolution or an extrusion.
bool is_freeform(const Surface& s) {
    return s.kind() == Surface::Kind::Nurbs || s.kind() == Surface::Kind::Revolution ||
        s.kind() == Surface::Kind::Extrusion;
}

}

Filler::PendingSection Filler::prepare_section(
    int ia,
    int ib,
    const bop_ff::Curve& section,
    const Point* origin,
    const std::vector<int>& candidates,
    const std::array<std::vector<int>, 2>& both,
    const std::vector<int>* ef,
    std::map<int, double>& before
) {

    double least = 0.0;

    if (is_freeform(form(ds.faces[ia], ia)) || is_freeform(form(ds.faces[ib], ib)))
        least = 5e-6;

    const double held = std::max({ds.faces[ia].tolerance, ds.faces[ib].tolerance, least});
    Section c;
    c.face_a = ia;
    c.face_b = ib;
    c.world = std::make_shared<const Curve>(section.curve);
    c.pcurve_a = std::make_shared<const Curve>(section.pcurve_a);
    c.pcurve_b = std::make_shared<const Curve>(section.pcurve_b);
    c.tolerance = std::max({section.tolerance, section.tangential, held, confusion});
    c.reduced = std::max({section.tolerance, held, confusion});
    PendingSection ps{ds.curves.size(), section.bound, origin, {}};
    ds.curves.push_back(std::move(c));
    put_curve_paves(
        ps,
        candidates,
        both,
        ef,
        before
    );

    return ps;
}

// ═══════════════════════════════════════════════════════════════════════════
// Vertices grown too far
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// How well a vertex fits one section it is on.
struct PaveFit {
    Filler::PendingSection* ps; // The section.
    Point q; // Point of the section at the pave.
    double t; // Parameter of the pave.
    double sq_dist; // Squared distance of the vertex from it.
    double sin_angle; // Sine of the angle between that way and the section.
    double tolerance; // Tolerance of the section.
};

/// A test whether a pave or the vertex a twin stands for is a vertex.
struct AtVertex {
    const DS& ds; // Data structure of the vertices.
    int v; // The vertex.

    /// Return whether a pave stands at it.
    bool operator()(const Pave& p) const {
        return ds.real(p.vertex) == v;
    }

    /// Return whether a twin is one of its.
    bool operator()(const std::pair<int, int>& twin) const {
        return ds.real(twin.first) == v;
    }
};

/// A test whether some section holds both vertices of a twin apart.
struct HeldApart {
    const DS& ds; // Data structure of the sections.
    const std::vector<Filler::PendingSection>& pending; // Sections of the pair of faces.

    /// Return whether one does.
    bool operator()(const std::pair<int, int>& twin) const {

        for (const Filler::PendingSection& other : pending) {
            const std::vector<Pave>& paves = ds.curves[other.curve].paves;

            if (has_vertex(ds, paves, ds.real(twin.first)) &&
                has_vertex(ds, paves, ds.real(twin.second)))
                return true;
        }

        return false;
    }
};

/// Drops a vertex from the sections it only reaches because it grew.
struct PaveFilter {
    Filler& filler; // Filler that holds the vertices.
    const std::map<int, double>& before; // Tolerances the vertices had.
    int v; // The vertex.
    const std::vector<PaveFit>& fits; // Its fit on every section it is on.
    const PaveFit& best; // The closest of them.

    /// Return the vertex another section holds at a fit, -1 for none.
    int twin_at(const PaveFit& e) const {

        const double fuzzy = filler.ds.fuzzy;

        for (const std::pair<int, int>& twin : e.ps->twins)
            if (filler.ds.real(twin.first) == v &&
                filler.at(twin.second).distance(e.q) <=
                filler.held_tol(before, twin.second) + e.tolerance + fuzzy)
                return twin.second;

        return -1;
    }

    /// Return whether a section ends at the vertex where the closest one passes.
    bool is_junction(const PaveFit& e) const {

        const DS& ds = filler.ds;
        const Section& c = ds.curves[e.ps->curve];
        const Curve& closest = *ds.curves[best.ps->curve].world;
        const std::pair<double, double> d_range = c.world->domain();
        const double d0 = d_range.first;
        const double d1 = d_range.second;
        const bool at_end = e.t <= d0 + 1e-9 * (d1 - d0) || e.t >= d1 - 1e-9 * (d1 - d0);
        const double reach = std::max(
            filler.held_tol(before, v),
            filler.extended_reach(
                v,
                c.face_a,
                c.face_b,
                0
            )
        ) +
            e.tolerance + best.tolerance + ds.fuzzy;

        return at_end && best.q.distance(e.q) <= reach &&
            foot_on(closest, e.q).distance(e.q) <= e.tolerance + best.tolerance + ds.fuzzy;
    }

    /// Drop the vertex where it fits a section badly and tighten it to the fits kept.
    void run() {

        DS& ds = filler.ds;
        double max_kept = -1.0;
        bool removed = false;

        for (const PaveFit& e : fits) {
            const int twin = twin_at(e);
            const double limit = 100.0 * std::max(e.tolerance * e.tolerance, best.sq_dist);
            const bool junction = twin < 0 && is_junction(e);

            if (junction || !(e.sq_dist > limit) || !(e.sin_angle < 0.5)) {
                max_kept = std::max(max_kept, e.sq_dist);
                continue;
            }

            std::vector<Pave>& paves = ds.curves[e.ps->curve].paves;

            if (twin >= 0)
                paves.push_back({twin, e.t});

            std::erase_if(paves, AtVertex{ds, v});
            std::erase_if(e.ps->twins, AtVertex{ds, v});
            removed = true;
        }

        const std::map<int, double>::const_iterator held = before.find(v);

        if (removed && max_kept >= 0.0 && held != before.end())
            ds.vertices[v].tolerance = std::max(held->second, std::sqrt(max_kept) + confusion);
    }
};

/// Return how well a pave fits its section.
PaveFit fit_of(const Filler& filler, Filler::PendingSection& ps, const Pave& p) {

    const Section& c = filler.ds.curves[ps.curve];
    const Point q = c.world->point_at(p.t);
    const Vector along = c.world->evaluate(p.t, 1)[1];
    const Vector way = q - filler.at(p.vertex);
    const double sq_dist = way.dot(way);
    const double sq_speed = along.dot(along);
    double sin_angle = 0.0;

    if (sq_dist > 1e-30 && sq_speed > 1e-30)
        sin_angle = way.cross(along).magnitude() / std::sqrt(sq_dist * sq_speed);

    return {&ps, q, p.t, sq_dist, sin_angle, c.tolerance};
}

}

void Filler::filter_paves_on_curves(
    std::vector<PendingSection>& pending,
    const std::map<int, double>& before
) {

    std::map<int, std::vector<PaveFit>> by_vertex;

    for (PendingSection& ps : pending)
        for (const Pave& p : ds.curves[ps.curve].paves)
            by_vertex[ds.real(p.vertex)].push_back(fit_of(*this, ps, p));

    for (const std::pair<const int, std::vector<PaveFit>>& item : by_vertex) {
        const std::vector<PaveFit>& fits = item.second;

        if (fits.size() < 2)
            continue;

        const PaveFit* best = &fits[0];

        for (const PaveFit& e : fits)
            if (e.sq_dist < best->sq_dist)
                best = &e;

        PaveFilter{*this, before, item.first, fits, *best}.run();
    }

    for (PendingSection& ps : pending)
        std::erase_if(ps.twins, HeldApart{ds, pending});
}

// ═══════════════════════════════════════════════════════════════════════════
// Places on sections
// ═══════════════════════════════════════════════════════════════════════════
void Filler::save_and_grow(std::map<int, double>& before, int v, double d) {

    before.emplace(ds.real(v), tol(v));
    grow(v, d);
}

bool Filler::section_leaves_vertex(const Curve& w, int v, double held) const {

    const std::pair<double, double> t_range = w.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;

    for (double k : {0.25, 0.5, 0.75})
        if (at(v).distance(w.point_at(t0 + k * (t1 - t0))) > held)
            return true;

    return false;
}

bool Filler::section_near_pave(const Section& c, double t) const {

    const Point here = c.world->point_at(t);

    for (const Pave& p : c.paves)
        if (at(p.vertex).distance(here) <=
            std::max(
                tol(p.vertex),
                extended_reach(
                    p.vertex,
                    c.face_a,
                    c.face_b,
                    0
                )
            ) + c.tolerance)
            return true;

    return false;
}

namespace {

/// Return whether a surface is freeform along one of its parameters.
bool freeform_along(const Surface& s, int d) {

    if (s.kind() == Surface::Kind::Extrusion)
        return d == 0 && s.profile().kind() == Curve::Kind::Nurbs;

    if (s.kind() == Surface::Kind::Revolution)
        return d == 1 && s.profile().kind() == Curve::Kind::Nurbs;

    return s.kind() == Surface::Kind::Nurbs;
}

/// Return the pave next to a parameter of a section on the way to another, else that one.
double next_pave(const Section& c, double t, double next) {

    for (const Pave& p : c.paves)
        if ((p.t - t) * (next - t) > 0.0 && std::abs(p.t - t) < std::abs(next - t))
            next = p.t;

    return next;
}

}

bool Filler::section_on_bound(
    const Section& c,
    double t,
    int side,
    bool widened_only
) const {

    int id;

    if (side)
        id = c.face_b;
    else
        id = c.face_a;

    const Surface& s = ds.surface_of(ds.faces[id]);
    const Region& region = ds.faces[id].region;
    const Point uv = pcurve_on(c, side).point_at(t);

    for (int d = 0; d < 2; ++d) {
        const double period = region.period[d];
        const double lo = region.lo[d];
        const double hi = region.hi[d];

        if (period > 0.0 && hi - lo >= period - region.eps)
            continue;

        std::pair<double, double> whole(-1e300, 1e300);

        if (widened_only && period == 0.0 && freeform_along(s, d))
            whole = s.domain(d);

        double x;

        if (period > 0.0)
            x = lo + std::remainder(uv[d] - lo, period);
        else
            x = uv[d];

        const bool at_lo = std::abs(x - lo) <= region.eps;
        const bool at_hi = std::abs(x - hi) <= region.eps ||
            (period > 0.0 && std::abs(x + period - hi) <= region.eps);

        if ((lo > whole.first + region.eps && at_lo) || (hi < whole.second - region.eps && at_hi))
            return true;
    }

    return false;
}

bool Filler::section_crease(const Section& c, double s) const {

    const Point ua = c.pcurve_a->point_at(s);
    const Point ub = c.pcurve_b->point_at(s);
    Vector na = ds.surface_of(ds.faces[c.face_a]).normal_at(ua[0], ua[1]);
    Vector nb = ds.surface_of(ds.faces[c.face_b]).normal_at(ub[0], ub[1]);
    na.normalize_self();
    nb.normalize_self();

    return 1.0 - std::abs(na.dot(nb)) <= 5e-9;
}

bool Filler::section_inside(
    const Section& s,
    int ia,
    int ib,
    double t,
    double next
) const {

    const double mid = 0.5 * (t + next_pave(s, t, next));

    return ds.faces[ia].region.state(s.pcurve_a->point_at(mid)) >= 0 &&
        ds.faces[ib].region.state(s.pcurve_b->point_at(mid)) >= 0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Vertices at the ends of sections
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Puts vertices both faces hold at the ends of a section that vanishes in a crease.
struct StickPaver {
    Filler& filler; // Filler that holds the vertices.
    Section& c; // The section.
    const std::vector<int>& candidates; // Vertices to choose from.
    std::map<int, double>& before; // Tolerances the vertices had.
    std::array<std::vector<int>, 2> held; // Vertices of each face.
    double t0; // Start of the section.
    double t1; // End of the section.
    int closest = -1; // Vertex found.
    double off = 1e300; // Its distance.

    /// Return whether both faces hold a vertex the section does not pass.
    bool shared(int v) const {
        return !has_vertex(filler.ds, c.paves, v) && holds_index(held[0], v) &&
            holds_index(held[1], v);
    }

    /// Return whether a section leaves a vertex into both faces.
    bool leaves_into(const Section& s, int v) const {

        const std::pair<double, double> range = s.world->domain();

        for (const Pave& p : s.paves) {
            if (filler.ds.real(p.vertex) != v)
                continue;

            if (filler.section_inside(
                s,
                c.face_a,
                c.face_b,
                p.t,
                range.first
            ) ||
                filler.section_inside(
                    s,
                    c.face_a,
                    c.face_b,
                    p.t,
                    range.second
                ))
                return true;
        }

        return false;
    }

    /// Return whether no section of the faces leaves a vertex.
    bool loose(int v) const {

        const std::vector<Section>& curves = filler.ds.curves;

        for (size_t k = curves.size();
            k-- > 0 && curves[k].face_a == c.face_a && curves[k].face_b == c.face_b;)
            if (leaves_into(curves[k], v))
                return false;

        return true;
    }

    /// Look for the closest vertex an end of the section reaches.
    void find_near(double t) {

        const Point end = c.world->point_at(t);
        double near;

        if (c.world->kind() == Curve::Kind::Nurbs)
            near = 1e-5;
        else
            near = 1e-6;

        closest = -1;
        off = 1e300;

        for (int v : candidates) {
            const double d = filler.at(v).distance(end);

            if (!(d < off) || !shared(v))
                continue;

            if (d < near ||
                (d <= filler.extended_reach(
                    v,
                    c.face_a,
                    c.face_b,
                    3
                ) &&
                loose(v))) {
                closest = v;
                off = d;
            }
        }
    }

    /// Look for the closest vertex along a crease and return where the section passes it.
    double find_along(double t, bool on_end) {

        const Curve& w = *c.world;
        double place = t;
        off = 1e300;

        for (int v : candidates) {
            if (!shared(v) || !loose(v))
                continue;

            const double far = filler.at(v).distance(w.point_at(t));
            double here;

            if (on_end)
                here = t;
            else
                here = parameter(
                    w,
                    filler.at(v),
                    t0,
                    t1
                );

            const Point foot = w.point_at(here);
            const double d = foot.distance(filler.at(v));

            if (!(d < off))
                continue;

            const bool creased = far * far <= 2e-7 && (on_end || filler.section_crease(c, here));

            if (creased || filler.one(c, foot, filler.at(v))) {
                closest = v;
                place = here;
                off = d;
            }
        }

        return place;
    }

    /// Put a vertex at one end where one sticks to it.
    void put(double t) {

        if (filler.section_near_pave(c, t) ||
            !filler.section_inside(
                c,
                c.face_a,
                c.face_b,
                t,
                t0 + t1 - t
            ))
            return;

        find_near(t);
        double place = t;

        if (closest < 0) {
            const bool on_end = filler.section_crease(c, t);

            if (!on_end && in_both_faces(filler.ds, c, t))
                return;

            place = find_along(t, on_end);
        }

        if (closest < 0)
            return;

        filler.save_and_grow(before, closest, off);
        c.paves.push_back({closest, place});
    }
};

}

void Filler::put_stick_paves(
    Section& c,
    const std::vector<int>& candidates,
    std::map<int, double>& before
) {

    const std::pair<double, double> t_range = c.world->domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    StickPaver paver{
        *this,
        c,
        candidates,
        before,
        {face_vertices(ds.faces[c.face_a]), face_vertices(ds.faces[c.face_b])},
        t0,
        t1
    };
    paver.put(t0);
    paver.put(t1);
}

namespace {

/// Return how fast the square of the distance of a curve from a point changes.
double leaving_speed(const Curve& w, const Point& p, double t) {

    const std::vector<Vector> d = w.evaluate(t, 1);

    return d[1].dot(Vector(d[0][0] - p[0], d[0][1] - p[1], d[0][2] - p[2]));
}

/// Return whether a curve turns toward a point or away from it somewhere.
bool turns_about(const Curve& w, const Point& p) {

    const std::pair<double, double> t_range = w.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;

    for (int k = 0; k < 32; ++k) {
        const double here = leaving_speed(w, p, t0 + (t1 - t0) * k / 32);

        if (here * leaving_speed(w, p, t0 + (t1 - t0) * (k + 1) / 32) <= 0.0)
            return true;
    }

    return false;
}

/// Return whether some twin of a section is a vertex.
bool has_twin(const Filler::PendingSection& ps, int v) {

    for (const std::pair<int, int>& twin : ps.twins)
        if (twin.second == v)
            return true;

    return false;
}

}

void Filler::put_ef_paves(
    PendingSection& ps,
    const std::vector<int>* ef,
    bool put_ef,
    std::map<int, double>& before
) {

    Section& c = ds.curves[ps.curve];
    const Curve& w = *c.world;

    if (!put_ef || !ef || w.kind() != Curve::Kind::Nurbs)
        return;

    const std::pair<double, double> t_range = w.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;

    for (int v : *ef) {
        const int rv = ds.real(v);

        if (has_vertex(ds, c.paves, rv) || has_twin(ps, rv))
            continue;

        const double t = parameter(
            w,
            at(v),
            t0,
            t1
        );

        if (!(t > t0 && t < t1) && !turns_about(w, at(v)))
            continue;

        const Point foot = w.point_at(t);
        const double d = foot.distance(at(v));
        const double step = resolution(w, std::max(d, tol(v)));

        if (d > std::min(foot.distance(w.point_at(t0)), foot.distance(w.point_at(t1))))
            continue;

        const Pave* taken = pave_near(c.paves, t, step);
        before.emplace(rv, tol(v));

        if (taken) {
            ps.twins.push_back({ds.real(taken->vertex), rv});
            continue;
        }

        save_and_grow(before, v, d);
        c.paves.push_back({v, t});
    }
}

void Filler::put_closing_pave(Section& c, bool closed, std::map<int, double>& before) {

    const Curve& w = *c.world;
    const std::pair<double, double> t_range = w.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    const double start = t0 + 1e-9 * std::max(1e-300, t1 - t0);
    const double stop = t1 - 1e-9 * std::max(1e-300, t1 - t0);
    bool has_t0 = false;
    bool has_t1 = false;

    for (const Pave& p : c.paves) {
        has_t0 = has_t0 || p.t <= start;
        has_t1 = has_t1 || p.t >= stop;
    }

    const bool within = in_both_faces(ds, c, t0) && in_both_faces(ds, c, t1);
    const std::vector<Pave> paves = c.paves;

    for (const Pave& p : paves) {
        const int v = ds.real(p.vertex);
        const double far = std::max(at(v).distance(w.point_at(t0)), at(v).distance(w.point_at(t1)));
        double reach;

        if (within)
            reach = extended_reach(
                v,
                c.face_a,
                c.face_b,
                0
            );
        else
            reach = 0.0;

        const double held = std::max(tol(v), reach) + c.tolerance + ds.fuzzy;

        if (!section_leaves_vertex(w, v, held) || far > held)
            continue;

        const bool lacks_end = p.t <= start && !has_t1;
        const bool lacks_start = p.t >= stop && !has_t0;

        if (closed && !lacks_end && !lacks_start)
            continue;

        save_and_grow(before, v, far);

        if (!closed || p.t > start)
            c.paves.push_back({v, t0});

        if (!closed || p.t <= start)
            c.paves.push_back({v, t1});

        return;
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Bounds that meet sections
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Return whether a bound stays on a surface from one parameter to another.
bool stays_on(
    const Surface& s,
    const Curve& bound,
    double from,
    double to,
    double tolerance
) {

    for (int k = 1; k <= 8; ++k)
        if (!(s.distance(bound.point_at(from + (to - from) * k / 8.0)) <= tolerance))
            return false;

    return true;
}

}

bool Filler::bound_covered_to_pave(const Section& c, double t) const {

    const std::array<int, 2> faces{c.face_a, c.face_b};
    const Point q = c.world->point_at(t);

    for (int side : {0, 1}) {
        if (!section_on_bound(
            c,
            t,
            side,
            false
        ) ||
            section_on_bound(
                c,
                t,
                1 - side,
                false
            ))
            continue;

        const Face& other = ds.faces[faces[1 - side]];

        for (int b : ds.face_blocks(faces[side])) {
            const PaveBlock& old = ds.blocks[b];

            if (old.edge < 0 || !on_block(old, q, ds.block_tolerance(old) + c.tolerance + ds.fuzzy))
                continue;

            const Curve& bound = ds.block_curve(old);
            const double tolerance = ds.block_tolerance(old) + other.tolerance + ds.fuzzy;
            const double from = parameter(
                bound,
                q,
                std::min(old.first.t, old.last.t),
                std::max(old.first.t, old.last.t)
            );

            for (const Pave& end : {old.first, old.last})
                if (ds.vertices[ds.real(end.vertex)].operand >= 0 &&
                    stays_on(
                        ds.surface_of(other),
                        bound,
                        from,
                        end.t,
                        tolerance
                    ))
                    return true;
        }
    }

    return false;
}

namespace {

/// Return the blocks of a face's edges that are common with others.
std::vector<int> common_edge_blocks(const DS& ds, int f) {

    std::vector<int> blocks;

    for (int e : ds.faces[f].edges)
        for (int b : ds.edges[e].blocks)
            if (ds.blocks[b].common >= 0)
                blocks.push_back(b);

    return blocks;
}

/// Return whether a crossing lies in a range two curves share.
bool in_overlap(const curve_intersection::Result& found, double t) {

    for (const curve_intersection::Overlap& o : found.overlaps)
        if ((t - o.a0) * (t - o.a1) <= 0.0)
            return true;

    return false;
}

/// Return whether a point lies in the ball of an end of a block, grown by a distance.
bool near_end(
    const Filler& filler,
    const PaveBlock& block,
    const Point& p,
    double reach
) {

    for (int v : {block.first.vertex, block.last.vertex})
        if (p.distance(filler.at(v)) <= filler.tol(v) + reach)
            return true;

    return false;
}

/// One positive-weight polynomial or rational Bezier span up to order sixteen.
struct BezArc {
    int order = 0; // Number of control points.
    bool rational = false; // Whether weights vary.
    std::array<std::array<double, 4>, 16> h{}; // Homogeneous control points.
    Box box{}; // Axis-aligned box of Euclidean controls.
    double mag = 0.0; // Largest absolute coordinate across controls.

    /// Return Euclidean control point i.
    Point control(int i) const {

        if (!rational)
            return Point(h[i][0], h[i][1], h[i][2]);

        const double inv = 1.0 / h[i][3];

        return Point(h[i][0] * inv, h[i][1] * inv, h[i][2] * inv);
    }

    /// Recompute Euclidean control box and coordinate magnitude.
    void update_bounds() {

        box = Box{};
        mag = 0.0;

        for (int i = 0; i < order; ++i) {
            const Point p = control(i);
            box.add(p);

            for (int d = 0; d < 3; ++d)
                mag = std::max(mag, std::abs(p[d]));
        }
    }

    /// Return diagonal length of the control box.
    double size() const {

        const Point lo(box.lo[0], box.lo[1], box.lo[2]);
        const Point hi(box.hi[0], box.hi[1], box.hi[2]);

        return lo.distance(hi);
    }

    /// Subdivide at the parameter midpoint into left and right Bezier spans.
    void split(BezArc& left, BezArc& right) const {

        left = *this;
        right = *this;

        for (int step = 1; step < order; ++step) {
            for (int i = 0; i < order - step; ++i)
                for (int d = 0; d < 4; ++d)
                    right.h[i][d] = 0.5 * (right.h[i][d] + right.h[i + 1][d]);

            left.h[step] = right.h[0];
        }

        left.update_bounds();
        right.update_bounds();
    }
};

/// Single-span NURBS curve paired with its Bezier control representation.
struct SpanPiece {
    NurbsCurve curve; // Single-span curve over its original knot interval.
    BezArc arc; // Bezier controls and bounds of the span.
};

/// Convert a single-span positive-weight NURBS curve into a BezArc; false if unsupported.
bool make_bez_arc(const NurbsCurve& piece, BezArc& arc) {

    const int order = piece.order();

    if (order < 2 || order > 16 || piece.cv_count() != order)
        return false;

    arc.order = order;
    arc.rational = piece.is_rational();
    const int dim = piece.dimension();

    for (int i = 0; i < order; ++i) {
        const double w = piece.weight(i);

        if (!(w > 0.0) || !std::isfinite(w))
            return false;

        const double* cv = piece.cv(i);
        double y = 0.0;
        double z = 0.0;

        if (dim > 1)
            y = cv[1];

        if (dim > 2)
            z = cv[2];

        double hw = 1.0;

        if (arc.rational)
            hw = w;

        if (!std::isfinite(cv[0]) || !std::isfinite(y) || !std::isfinite(z))
            return false;

        arc.h[i] = {cv[0], y, z, hw};
    }

    arc.update_bounds();

    return true;
}

/// Check whether c has order <= 16 and finite positive weights, filling its control box.
bool curve_controls_box(const NurbsCurve& c, Box& total) {

    const int order = c.order();
    const int count = c.cv_count();

    if (order < 2 || order > 16 || count < order)
        return false;

    for (int i = 0; i < count; ++i) {
        const double w = c.weight(i);
        const Point p = c.get_cv(i);

        if (!(w > 0.0) || !std::isfinite(w))
            return false;

        for (int d = 0; d < 3; ++d)
            if (!std::isfinite(p[d]))
                return false;

        total.add(p);
    }

    return true;
}

/// Return the control box of the B-spline basis functions active at mid.
Box active_span_box(const NurbsCurve& c, double mid) {

    const int first = nurbsknot::find_span(
        c.order(),
        c.cv_count(),
        c.m_nurbsknot,
        mid
    );
    Box box;

    for (int i = first; i < first + c.order(); ++i)
        box.add(c.get_cv(i));

    return box;
}

/// Extract Bezier span pieces of c that overlap filter within gap; false on failure.
bool extract_span_pieces(
    const NurbsCurve& c,
    const Box* filter,
    double gap,
    std::vector<SpanPiece>& out,
    Box& total
) {

    out.clear();
    total = Box{};

    if (!curve_controls_box(c, total))
        return false;

    if (filter && !total.overlaps(*filter, gap))
        return true;

    const std::vector<double> kv = c.get_span_vector();

    if (kv.size() < 2)
        return false;

    if (kv.size() == 2 && c.cv_count() == c.order()) {
        BezArc arc;

        if (!make_bez_arc(c, arc))
            return false;

        if (!filter || arc.box.overlaps(*filter, gap))
            out.push_back({c, arc});

        return true;
    }

    for (size_t i = 1; i < kv.size(); ++i) {
        if (!(kv[i] > kv[i - 1]))
            continue;

        if (filter && !active_span_box(c, 0.5 * (kv[i - 1] + kv[i])).overlaps(*filter, gap))
            continue;

        NurbsCurve piece;

        if (!curve_intersection::trimmed_piece(
            c,
            kv[i - 1],
            kv[i],
            piece
        ))
            return false;

        BezArc arc;

        if (!make_bez_arc(piece, arc))
            return false;

        if (!filter || arc.box.overlaps(*filter, gap))
            out.push_back({std::move(piece), arc});
    }

    return true;
}

/// Return true when every control of arc lies within radius of center.
bool arc_in_ball(const BezArc& arc, const Point& center, double radius) {

    if (!(radius > 0.0))
        return false;

    for (int i = 0; i < arc.order; ++i)
        if (arc.control(i).distance(center) > radius)
            return false;

    return true;
}

/// Return true when all pairs on (a, b) within reach must fall inside an endpoint ball.
bool pair_in_end_balls(
    const BezArc& a,
    const BezArc& b,
    const std::array<std::pair<Point, double>, 2>& ends,
    double reach,
    double pad
) {

    for (const std::pair<Point, double>& end : ends) {
        if (arc_in_ball(b, end.first, end.second + reach - pad))
            return true;

        if (arc_in_ball(a, end.first, end.second - pad))
            return true;
    }

    return false;
}

/// Return true when raw separates the control hulls of a and b by more than margin.
bool arcs_apart_along(
    const BezArc& a,
    const BezArc& b,
    const Vector& raw,
    double margin
) {

    const double len = raw.magnitude();

    if (!(len > 0.0) || !std::isfinite(len))
        return false;

    const Vector axis = raw * (1.0 / (len * (1.0 + 8.0 * std::numeric_limits<double>::epsilon())));
    const Point origin = a.control(0);
    double a_lo = 0.0;
    double a_hi = 0.0;

    for (int i = 1; i < a.order; ++i) {
        const double v = (a.control(i) - origin).dot(axis);
        a_lo = std::min(a_lo, v);
        a_hi = std::max(a_hi, v);
    }

    double b_lo = (b.control(0) - origin).dot(axis);
    double b_hi = b_lo;

    for (int i = 1; i < b.order; ++i) {
        const double v = (b.control(i) - origin).dot(axis);
        b_lo = std::min(b_lo, v);
        b_hi = std::max(b_hi, v);
    }

    return a_hi + margin < b_lo || b_hi + margin < a_lo;
}

/// Return true when chord-orthogonal or cross-product axes separate the control hulls.
bool arcs_hulls_apart(const BezArc& a, const BezArc& b, double margin) {

    const Vector ca = a.control(a.order - 1) - a.control(0);
    const Vector cb = b.control(b.order - 1) - b.control(0);
    const Vector delta(
        0.5 * ((b.box.lo[0] - a.box.lo[0]) + (b.box.hi[0] - a.box.hi[0])),
        0.5 * ((b.box.lo[1] - a.box.lo[1]) + (b.box.hi[1] - a.box.hi[1])),
        0.5 * ((b.box.lo[2] - a.box.lo[2]) + (b.box.hi[2] - a.box.hi[2]))
    );
    const double ca2 = ca.dot(ca);
    const double cb2 = cb.dot(cb);
    Vector across_a = delta;

    if (ca2 > 0.0)
        across_a = delta - ca * (delta.dot(ca) / ca2);

    if (arcs_apart_along(
        a,
        b,
        across_a,
        margin
    ))
        return true;

    if (cb2 > 0.0 &&
        arcs_apart_along(
            a,
            b,
            delta - cb * (delta.dot(cb) / cb2),
            margin
        ))
        return true;

    return arcs_apart_along(
        a,
        b,
        ca.cross(cb),
        margin
    );
}

/// Bound every tangent of arc within half_angle of unit chord axis via Floater's cone theorem.
bool arc_tangent_cone(const BezArc& arc, Vector& axis, double& half_angle) {

    axis = arc.control(arc.order - 1) - arc.control(0);

    if (!axis.normalize_self())
        return false;

    half_angle = 0.0;

    for (int i = 0; i + 1 < arc.order; ++i) {
        int last = i + 1;

        if (arc.rational)
            last = arc.order - 1;

        for (int j = i + 1; j <= last; ++j) {
            const Vector chord = arc.control(j) - arc.control(i);
            const double along = chord.dot(axis);

            if (!(along > 0.0))
                return false;

            const double across = chord.cross(axis).magnitude();
            half_angle = std::max(half_angle, std::atan2(across, along));
        }
    }

    return half_angle < 1.5;
}

/// Certify that no tangent pair on (a, b) can exceed the 0.05 cross-product threshold.
bool cones_cannot_cross(const BezArc& a, const BezArc& b) {

    Vector ua;
    Vector ub;
    double aa = 0.0;
    double ab = 0.0;

    if (!arc_tangent_cone(a, ua, aa) || !arc_tangent_cone(b, ub, ab))
        return false;

    const double between = std::atan2(ua.cross(ub).magnitude(), std::abs(ua.dot(ub)));

    return between + aa + ab <= 0.049;
}

/// Stack entry for Bezier span-pair transverse crossing pruning.
struct ArcPair {
    BezArc a; // Sub-span of section curve.
    BezArc b; // Sub-span of bound curve.
    int depth = 0; // Total midpoint bisections performed.
};

/// Push the two halves of the wider span in node onto stack.
void split_wider_arc(const ArcPair& node, std::vector<ArcPair>& stack) {

    BezArc left;
    BezArc right;

    if (node.a.size() >= node.b.size()) {
        node.a.split(left, right);
        stack.push_back({left, node.b, node.depth + 1});
        stack.push_back({right, node.b, node.depth + 1});
    } else {
        node.b.split(left, right);
        stack.push_back({node.a, left, node.depth + 1});
        stack.push_back({node.a, right, node.depth + 1});
    }
}

/// Return false when convex hulls and hodograph cones certify no valid interior crossing exists.
bool arcs_may_cross_transversely(
    const BezArc& first,
    const BezArc& second,
    const std::array<std::pair<Point, double>, 2>& ends,
    double reach
) {

    const double eps = std::numeric_limits<double>::epsilon();
    const double pad = 64.0 * eps * std::max({1.0, first.mag, second.mag});
    const double margin = reach + pad;
    std::vector<ArcPair> stack{{first, second, 0}};
    int steps = 0;

    while (!stack.empty()) {
        if (++steps > 4096)
            return true;

        const ArcPair node = stack.back();
        stack.pop_back();

        if (!node.a.box.overlaps(node.b.box, margin))
            continue;

        if (pair_in_end_balls(
            node.a,
            node.b,
            ends,
            reach,
            pad
        ))
            continue;

        if (arcs_hulls_apart(node.a, node.b, margin) || cones_cannot_cross(node.a, node.b))
            continue;

        if (node.depth >= 18 || std::max(node.a.size(), node.b.size()) <= reach)
            return true;

        split_wider_arc(node, stack);
    }

    return false;
}

/// Cuts a section where it crosses the bounds both its faces share.
struct BoundCutter {
    Filler& filler; // Filler that holds the bounds.
    Section& c; // The section.
    const Curve& section; // Its curve over its range alone.
    NurbsCurve spans; // That curve in polynomial spans.
    std::set<int>& made; // Vertices made at the crossings.
    double t0; // Start of the section.
    double t1; // End of the section.
    std::vector<SpanPiece> sec_pieces{}; // Extracted Bezier spans of section.
    Box sec_box{}; // Control bounding box of section.
    bool sec_ready = false; // True when sec_pieces covers spans cleanly.

    /// Precompute section NURBS and its Bezier span pieces once for all shared bounds.
    BoundCutter(
        Filler& owner,
        Section& sec,
        const Curve& trimmed,
        std::set<int>& out,
        double from,
        double to
    )
        : filler(owner),
        c(sec),
        section(trimmed),
        spans(trimmed.nurbs()),
        made(out),
        t0(from),
        t1(to) {
        sec_ready = extract_span_pieces(
            spans,
            nullptr,
            0.0,
            sec_pieces,
            sec_box
        );
    }

    /// Append non-tangent isolated crossings of two NURBS pieces mapped to true parameters.
    void collect_hits(
        const NurbsCurve& a,
        const NurbsCurve& b,
        const Curve& along,
        double reach,
        std::vector<std::array<double, 2>>& hits
    ) const {

        const curve_intersection::Result found = curve_intersection::intersect(a, b, reach);

        for (const curve_intersection::Hit& hit : found.points)
            if (!hit.tangent && !in_overlap(found, hit.a))
                hits.push_back({true_parameter(section, hit.a), true_parameter(along, hit.b)});
    }

    /// Intersect only the span pairs not ruled out by hull separation, end balls, or tangent cones.
    bool filtered_crossings(
        const PaveBlock& block,
        const Curve& along,
        const NurbsCurve& b,
        double reach,
        std::vector<std::array<double, 2>>& hits
    ) const {

        if (!sec_ready)
            return false;

        double mag = 1.0;

        for (int d = 0; d < 3; ++d)
            mag = std::max({mag, std::abs(sec_box.lo[d]), std::abs(sec_box.hi[d])});

        const double gap = reach + 64.0 * std::numeric_limits<double>::epsilon() * mag;
        std::vector<SpanPiece> b_pieces;
        Box b_box;

        if (!extract_span_pieces(
            b,
            &sec_box,
            gap,
            b_pieces,
            b_box
        ))
            return false;

        if (b_pieces.empty())
            return true;

        const std::array<std::pair<Point, double>, 2> ends{{
            {filler.at(block.first.vertex), filler.tol(block.first.vertex)},
            {filler.at(block.last.vertex), filler.tol(block.last.vertex)}
        }};

        for (const SpanPiece& sa : sec_pieces)
            for (const SpanPiece& sb : b_pieces)
                if (arcs_may_cross_transversely(
                    sa.arc,
                    sb.arc,
                    ends,
                    reach
                ))
                    collect_hits(
                        sa.curve,
                        sb.curve,
                        along,
                        reach,
                        hits
                    );

        return true;
    }

    /// Return the parameters of the section and of a bound where they cross.
    std::vector<std::array<double, 2>> crossings(const PaveBlock& block, double reach) const {

        std::vector<std::array<double, 2>> hits;
        Curve along = filler.ds.block_curve(block);

        try {
            if (!along.set_domain(
                std::min(block.first.t, block.last.t),
                std::max(block.first.t, block.last.t)
            ))
                return {};

            const NurbsCurve& b = along.nurbs();

            if (filtered_crossings(
                block,
                along,
                b,
                reach,
                hits
            ))
                return hits;

            if (!nurbs_spans_overlap(spans, b, reach))
                return {};

            collect_hits(
                spans,
                b,
                along,
                reach,
                hits
            );
        } catch (const std::exception&) {
            return {};
        }

        return hits;
    }

    /// Return whether the section runs across a bound at a crossing.
    bool runs_across(double t, const Vector& bound, double step) const {

        const Curve& w = *c.world;
        Vector tangent = w.tangent_at(t);
        Vector chord = w.point_at(std::min(t1, t + step)) - w.point_at(std::max(t0, t - step));
        Vector z = bound;

        if (!tangent.normalize_self() || !chord.normalize_self() || !z.normalize_self())
            return false;

        return !(tangent.cross(z).magnitude() <= 0.05) && !(chord.cross(z).magnitude() <= 0.05);
    }

    /// Return whether a crossing cuts the section and the bound away from the bound's ends.
    bool cuts(
        double t,
        double s,
        const PaveBlock& block,
        double reach,
        double step
    ) const {

        const Curve& w = *c.world;
        const Curve& bound = filler.ds.block_curve(block);
        const Point q = w.point_at(t);
        const Point r = bound.point_at(s);

        if (q.distance(r) > reach || !runs_across(t, bound.tangent_at(s), step) ||
            filler.section_near_pave(c, t))
            return false;

        return !near_end(
            filler,
            block,
            r,
            reach
        );
    }

    /// Cut the section where it crosses a bound.
    void cut(const PaveBlock& block) {

        const double reach = c.tolerance + filler.ds.block_tolerance(block) + filler.ds.fuzzy;
        const std::vector<std::array<double, 2>> hits = crossings(block, reach);

        if (hits.empty())
            return;

        const double span = 2.0 * (t1 - t0) / std::max(1, spans.cv_count());
        const double step = std::min(
            0.05 * (t1 - t0),
            std::max(20.0 * Filler::resolution(*c.world, reach), span)
        );

        for (const std::array<double, 2>& hit : hits) {
            if (!cuts(
                hit[0],
                hit[1],
                block,
                reach,
                step
            ))
                continue;

            const int v = filler.ds.add_vertex(c.world->point_at(hit[0]), c.tolerance);
            made.insert(v);
            c.paves.push_back({v, hit[0]});
        }
    }
};

}

bool Filler::twins_apart(int block, int face) const {

    const PaveBlock& bound = ds.blocks[block];
    const Curve& c = ds.curve_of(ds.edges[bound.edge]);

    for (int b : common_edge_blocks(ds, face)) {
        const int twin = ds.blocks[b].edge;

        if (twin < 0 || ds.image(b) != ds.image(block))
            continue;

        for (double share : {0.25, 0.5, 0.75}) {
            const double t = bound.first.t + share * (bound.last.t - bound.first.t);
            const Point p = c.point_at(t);

            if (nearest(ds.edges[twin], p).distance(p) > confusion)
                return true;
        }
    }

    return false;
}

void Filler::cut_shared_bounds(Section& c, bool crossing, std::set<int>& shared_crossings) {

    const std::pair<double, double> t_range = c.world->domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;

    const bool creased = !crossing && section_crease(c, t0 + 0.25 * (t1 - t0)) &&
        section_crease(c, 0.5 * (t0 + t1)) && section_crease(c, t0 + 0.75 * (t1 - t0));
    std::set<int> theirs;

    for (int b : common_edge_blocks(ds, c.face_b))
        theirs.insert(ds.image(b));

    Curve section = *c.world;

    if (theirs.empty() || !section.set_domain(t0, t1))
        return;

    if (creased && !CrossingTrace{*this, {c.face_a, c.face_b}}.pass_through())
        return;

    BoundCutter cutter(
        *this,
        c,
        section,
        shared_crossings,
        t0,
        t1
    );
    std::set<int> seen;

    for (int b : common_edge_blocks(ds, c.face_a)) {
        const int id = ds.image(b);

        if (ds.blocks[b].edge < 0 || !theirs.count(id) || (creased && !twins_apart(b, c.face_b)))
            continue;

        if (seen.insert(id).second)
            cutter.cut(ds.blocks[b]);
    }
}

namespace {

/// Return whether a kind of surface is an elementary one.
bool is_elementary(Surface::Kind k) {
    return k >= Surface::Kind::Plane && k <= Surface::Kind::Torus;
}

/// Puts vertices at the open ends of a section and at the start of a closed one.
struct EndPaver {
    Filler& filler; // Filler that holds the vertices.
    Section& c; // The section.
    bool planes; // Whether both faces are planes.
    bool closed_cut; // Whether a closed form gives the section.
    double t0; // Start of the section.
    double t1; // End of the section.

    /// Return whether the section runs from an end into both faces.
    bool deep(double t, bool cross) const {

        const DS& ds = filler.ds;
        const double mid = 0.5 * (t + next_pave(c, t, t0 + t1 - t));

        if (ds.faces[c.face_a].region.state(c.pcurve_a->point_at(mid)) <= 0 ||
            ds.faces[c.face_b].region.state(c.pcurve_b->point_at(mid)) <= 0)
            return false;

        if (!cross)
            return true;

        const bool creased = filler.section_crease(c, t) && filler.section_crease(c, mid);

        return !creased && !filler.bound_covered_to_pave(c, t);
    }

    /// Return whether a vertex of the section all but reaches an end.
    bool held_end(double t) const {

        for (const Pave& p : c.paves) {
            const double reach = std::max(
                filler.tol(p.vertex),
                filler.extended_reach(
                    p.vertex,
                    c.face_a,
                    c.face_b,
                    0
                )
            );

            if (filler.at(p.vertex).distance(c.world->point_at(t)) <=
                2.0 * (reach + c.tolerance + filler.ds.fuzzy))
                return true;
        }

        return false;
    }

    /// Return whether an end needs a vertex.
    bool open_end(double t) const {

        if (filler.section_near_pave(c, t) ||
            !filler.section_inside(
                c,
                c.face_a,
                c.face_b,
                t,
                t0 + t1 - t
            ) ||
            !in_both_faces(filler.ds, c, t))
            return false;

        if (planes)
            return true;

        const bool bound_a = filler.section_on_bound(
            c,
            t,
            0,
            false
        );
        const bool bound_b = filler.section_on_bound(
            c,
            t,
            1,
            false
        );
        const bool any_bound = bound_a || bound_b;

        if (!closed_cut && !any_bound)
            return true;

        if (c.world->kind() == Curve::Kind::Nurbs && any_bound && held_end(t))
            return false;

        const bool widened_a = filler.section_on_bound(
            c,
            t,
            0,
            true
        );
        const bool widened_b = filler.section_on_bound(
            c,
            t,
            1,
            true
        );

        if (closed_cut)
            return (!widened_a || !widened_b) && deep(t, any_bound);

        return deep(t, true) &&
            ((!widened_a && !widened_b) || (bound_a && bound_b) || !filler.section_crease(c, t));
    }

    /// Put a vertex at an end and return it.
    int put(double t, bool joint) {

        const int v = filler.ds.add_vertex(c.world->point_at(t), c.tolerance);
        filler.ds.vertices[v].joint = joint;
        c.paves.push_back({v, t});

        return v;
    }

    /// Put a vertex where a closed section starts, or keep the one there.
    void put_origin(double t) {

        DS& ds = filler.ds;
        const Point start = c.world->point_at(t);
        bool found = false;

        for (const Pave& p : c.paves)
            if (filler.at(p.vertex).distance(start) <= filler.tol(p.vertex) + c.tolerance) {
                ds.vertices[ds.real(p.vertex)].joint = false;
                found = true;
            }

        if (!found)
            c.paves.push_back({ds.add_vertex(start, c.tolerance), t});
    }
};

}

void Filler::put_bound_paves(PendingSection& ps, bool closed, std::vector<SectionBound>& bounds) {

    Section& c = ds.curves[ps.curve];
    const Curve& w = *c.world;
    const std::pair<double, double> t_range = w.domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    const int made = static_cast<int>(ds.vertices.size());
    const Face& fa = ds.faces[c.face_a];
    const Face& fb = ds.faces[c.face_b];
    const bool planes = form(fa, c.face_a).kind() == Surface::Kind::Plane &&
        form(fb, c.face_b).kind() == Surface::Kind::Plane;
    const bool elementary = is_elementary(ds.surface_of(fa).kind()) &&
        is_elementary(ds.surface_of(fb).kind());
    EndPaver paver{*this, c, planes, w.kind() != Curve::Kind::Nurbs || elementary, t0, t1};

    if (paver.open_end(t0)) {
        const int v = paver.put(t0, !ps.bound[0]);

        if (closed)
            c.paves.push_back({v, t1});
    }

    if (paver.open_end(t1))
        paver.put(t1, !ps.bound[1]);

    if (ps.origin) {
        const double t = parameter(
            w,
            *ps.origin,
            t0,
            t1
        );

        if (w.point_at(t).distance(*ps.origin) <= c.tolerance + confusion + ds.fuzzy)
            paver.put_origin(t);
    }

    std::set<int> shared_crossings;
    cut_shared_bounds(c, ps.crossing, shared_crossings);

    for (const Pave& p : c.paves)
        if (p.vertex >= made)
            bounds.push_back({static_cast<int>(ps.curve), p, shared_crossings.count(p.vertex) > 0});
}

void Filler::end_section(
    PendingSection& ps,
    const std::vector<int>& candidates,
    const std::vector<int>* ef,
    bool put_ef,
    std::map<int, double>& before,
    std::vector<SectionBound>& bounds
) {

    Section& c = ds.curves[ps.curve];
    const std::pair<double, double> t_range = c.world->domain();
    const double t0 = t_range.first;
    const double t1 = t_range.second;
    const bool closed = c.world->point_at(t0).distance(c.world->point_at(t1)) <= c.tolerance;
    put_stick_paves(c, candidates, before);
    put_ef_paves(
        ps,
        ef,
        put_ef,
        before
    );
    put_closing_pave(c, closed, before);
    put_bound_paves(ps, closed, bounds);
    std::sort(c.paves.begin(), c.paves.end(), earlier);
    std::vector<Pave> paves;

    for (const Pave& p : c.paves) {
        const int v = ds.real(p.vertex);

        if (!paves.empty() && v == ds.real(paves.back().vertex) &&
            p.t - paves.back().t < 1e-9 * (t1 - t0))
            continue;

        paves.push_back({v, p.t});
    }

    c.paves = std::move(paves);
}

// ═══════════════════════════════════════════════════════════════════════════
// Pieces of sections
// ═══════════════════════════════════════════════════════════════════════════
PaveBlock Filler::section_piece(size_t curve, size_t i) const {

    const Pave& first = ds.curves[curve].paves[i];
    const Pave& last = ds.curves[curve].paves[i + 1];
    PaveBlock piece;
    piece.curve = static_cast<int>(curve);
    piece.first = {ds.real(first.vertex), first.t};
    piece.last = {ds.real(last.vertex), last.t};

    return piece;
}

namespace {

/// Return where a curve leaves the ball about its start, its end where it never does.
double ball_exit(
    const Curve& w,
    double from,
    double to,
    const Point& centre,
    double radius
) {

    for (int i = 1; i <= 16; ++i) {
        const double t = from + (to - from) * i / 16;

        if (!(w.point_at(t).distance(centre) > radius))
            continue;

        double in = from + (to - from) * (i - 1) / 16;
        double out = t;

        for (int k = 0; k < 28; ++k) {
            const double mid = 0.5 * (in + out);

            if (w.point_at(mid).distance(centre) > radius)
                out = mid;
            else
                in = mid;
        }

        return 0.5 * (in + out);
    }

    return to;
}

}

bool Filler::span_covered(
    const Curve& w,
    double held,
    double t1,
    int v1,
    double t2,
    int v2
) const {

    if (std::abs(t2 - t1) < 1e-9)
        return true;

    const double f = ball_exit(
        w,
        t1,
        t2,
        at(v1),
        std::max(tol(v1), held)
    );
    const double l = ball_exit(
        w,
        t2,
        t1,
        at(v2),
        std::max(tol(v2), held)
    );
    const double eps = std::max(0.1 * resolution(w, held), 1e-9);

    if (t2 > t1)
        return t2 - f < eps || l - t1 < eps || f > l;

    return f - t2 < eps || t1 - l < eps || f < l;
}

bool Filler::covered(const PaveBlock& piece) const {
    return span_covered(
        ds.block_curve(piece),
        ds.curves[piece.curve].tolerance,
        piece.first.t,
        piece.first.vertex,
        piece.last.t,
        piece.last.vertex
    );
}

bool Filler::one(const Section& c, const Point& p, const Point& q) const {

    if (!(p.distance(q) <= 1e-3))
        return false;

    for (double k : {0.25, 0.5, 0.75})
        for (int f : {c.face_a, c.face_b})
            if (!(ds.surface_of(ds.faces[f]).distance(p + (q - p) * k) <= c.tolerance + ds.fuzzy))
                return false;

    return true;
}

bool Filler::in_faces(const PaveBlock& piece) const {
    return in_both_faces(ds, ds.curves[piece.curve], 0.5 * (piece.first.t + piece.last.t));
}

// ═══════════════════════════════════════════════════════════════════════════
// Existing blocks along sections
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Tells which block of either face a piece of a section lies on.
struct PieceMatcher {

    /// A block of either face held against the piece.
    struct Candidate {
        const PaveBlock& old; // The block.
        const Curve& curve; // Its curve.
        double lo; // Lower end of its range.
        double hi; // Upper end of its range.
        bool in_both; // Whether both faces hold it.
        bool strip; // Whether both hold it and the piece hangs on nothing else.
        bool same_ends; // Whether it ends with the piece.
        double fat; // Distance its vertices reach.
        double reach; // Distance the piece may lie off it.
    };

    const Filler& filler; // Filler that holds the blocks.
    const DS& ds; // Its data structure.
    const PaveBlock& block; // The piece.
    bool bounds; // Whether a block of one face must end with the piece.
    const Section& c; // Section of the piece.
    const Curve& w; // Curve of the section.
    double held; // Distance the vertices of the piece reach.
    Point mid; // Middle of the piece.
    bool adrift; // Whether the piece hangs on nothing but its own ends.

    /// Return whether an edge that bounds both faces runs at a place of the piece.
    bool rim(int b, double k) const {

        if (!filler.face_bounded(ds.faces[c.face_a], b) ||
            !filler.face_bounded(ds.faces[c.face_b], b))
            return false;

        const PaveBlock& edge = ds.blocks[b];

        return filler.on_block(
            edge,
            ds.block_point(block, k),
            std::max(held, ds.block_tolerance(edge) + ds.fuzzy)
        );
    }

    /// Return whether edges that bound both faces run along the whole piece.
    bool kept() const {

        const std::vector<int> around = filler.face_blocks(ds.faces[c.face_a]);

        for (int i = 0; i < 24; ++i) {
            bool found = false;

            for (int b : around)
                found = found || rim(b, i / 23.0);

            if (!found)
                return false;
        }

        return true;
    }

    /// Return whether a block may not stand for the piece whatever its place.
    bool excluded(const PaveBlock& old, bool in_both) const {

        if (ds.degenerated(old) || (old.edge < 0 && !in_both))
            return true;

        const bool block_closed = block.first.vertex == block.last.vertex;

        if ((old.first.vertex == old.last.vertex) == block_closed)
            return false;

        return (bounds && !in_both) || block_closed;
    }

    /// Return whether a block is common with an edge or lies in some face.
    bool is_shared(int b) const {

        if (ds.blocks[b].common >= 0)
            return true;

        for (const Face& g : ds.faces)
            if (holds_index(g.in_blocks, b))
                return true;

        return false;
    }

    /// Return whether a block runs the way of the piece at its middle.
    bool aligned(const Candidate& x) const {

        const Vector t1 = w.tangent_at(0.5 * (block.first.t + block.last.t));
        const Vector t2 = x.curve.tangent_at(parameter(
            x.curve,
            mid,
            x.lo,
            x.hi
        ));

        return t1.magnitude() > 1e-15 && t2.magnitude() > 1e-15 &&
            std::abs(t1.normalized().dot(t2.normalized())) >= 0.9063;
    }

    /// Return how far a curved piece may lie off a block between the same vertices.
    double slant_reach(double fat) const {

        const Surface& sa = ds.surface_of(ds.faces[c.face_a]);
        const Surface& sb = ds.surface_of(ds.faces[c.face_b]);
        const std::pair<double, double> uva = sa.closest_parameters(mid);
        const double ua = uva.first;
        const double va = uva.second;
        const std::pair<double, double> uvb = sb.closest_parameters(mid);
        const double ub = uvb.first;
        const double vb = uvb.second;
        const double sine =
            sa.normal_at(ua, va).normalized().cross(sb.normal_at(ub, vb).normalized()).magnitude();
        const double scale = std::clamp(1.0 / std::max(sine, 0.01), 1.0, 100.0);
        const double own = c.tolerance + ds.fuzzy;

        return std::min(
            1e-3,
            std::max(2.0 * std::min(10.0 * own, std::max(own, fat)), scale * own)
        );
    }

    /// Find the parameter of a block nearest to a point, false where it cannot be cut to its range.
    bool foot(const Candidate& x, const Point& p, double& t) const {

        if (x.curve.kind() != Curve::Kind::Nurbs) {
            t = parameter(
                x.curve,
                p,
                x.lo,
                x.hi
            );

            return true;
        }

        t = x.curve.closest_parameter(p);

        if (!(t < x.lo || t > x.hi))
            return true;

        NurbsCurve piece;

        if (!curve_intersection::trimmed_piece(
            x.curve.nurbs(),
            x.lo,
            x.hi,
            piece
        ))
            return false;

        t = piece.closest_parameter(p);

        return true;
    }

    /// Return whether a point lies on a block or on a vertex at its ends.
    bool in_span(const Candidate& x, const Point& p, double tolerance) const {

        double t;

        if (!foot(x, p, t))
            return false;

        const Point q = x.curve.point_at(t);
        const double radial = 1e-12 * q.distance(p);
        const bool ahead = t <= x.lo && (p - q).dot(x.curve.tangent_at(x.lo)) < -radial;

        if (!ahead && !(t >= x.hi && (p - q).dot(x.curve.tangent_at(x.hi)) > radial))
            return q.distance(p) <= x.reach || (x.strip && filler.one(c, p, q));

        for (int v : {x.old.first.vertex, x.old.last.vertex})
            if (p.distance(filler.at(v)) <= filler.tol(v) + tolerance + ds.fuzzy)
                return true;

        return false;
    }

    /// Return whether a block ends with the piece.
    bool ends_with(const Candidate& x) const {

        const int first = block.first.vertex;
        const int last = block.last.vertex;

        for (int v : {x.old.first.vertex, x.old.last.vertex}) {
            const double apart = std::min(
                filler.at(v).distance(filler.at(first)),
                filler.at(v).distance(filler.at(last))
            );

            if (ds.real(v) != ds.real(first) && ds.real(v) != ds.real(last) &&
                !(apart <= x.reach + filler.tol(v) + x.fat))
                return false;
        }

        return true;
    }

    /// Return whether the piece lies on a block from end to end.
    bool lies_on(const Candidate& x, bool runs_alike) const {

        if (!x.same_ends && !(runs_alike && in_span(x, mid, c.tolerance)))
            return false;

        for (const Pave& end : {block.first, block.last}) {
            const int v = ds.real(end.vertex);

            if (v != ds.real(x.old.first.vertex) && v != ds.real(x.old.last.vertex) &&
                !in_span(x, w.point_at(end.t), filler.tol(end.vertex)))
                return false;
        }

        return !bounds || x.in_both || ends_with(x);
    }

    /// Return a block held against the piece at the distance their tolerances give.
    Candidate candidate(const PaveBlock& old, bool in_both) const {

        const double lo = std::min(old.first.t, old.last.t);
        const double hi = std::max(old.first.t, old.last.t);
        const bool same_ends = filler.key(old) == filler.key(block);
        double fat = std::max(filler.tol(old.first.vertex), filler.tol(old.last.vertex));

        if (same_ends)
            fat = std::max({filler.tol(block.first.vertex), filler.tol(block.last.vertex), fat});

        fat += ds.fuzzy;
        const double reach = ds.block_tolerance(old) + c.tolerance + ds.fuzzy;

        return {
            old,
            ds.block_curve(old),
            lo,
            hi,
            in_both,
            adrift && in_both,
            same_ends,
            fat,
            reach
        };
    }

    /// Return whether the middle of a block lies on both faces at their own tolerances.
    bool on_both_faces(int b) const {

        const Point p = ds.block_point(ds.blocks[b], 0.5);

        for (int f : {c.face_a, c.face_b}) {
            const double own = ds.faces[f].tolerance + ds.block_tolerance(ds.blocks[b]);

            if (ds.surface_of(ds.faces[f]).distance(p) > own + ds.fuzzy)
                return false;
        }

        return true;
    }

    /// Return how far the piece's middle is off a block that stands for it, 1e300 for another.
    double distance(int b) const {

        const PaveBlock& old = ds.blocks[b];
        const bool in_both = filler.face_has(ds.faces[c.face_a], b) &&
            filler.face_has(ds.faces[c.face_b], b);

        if (excluded(old, in_both))
            return 1e300;

        Candidate x = candidate(old, in_both);
        double twice;

        if (in_both)
            twice = 2.0;
        else
            twice = 1.0;

        double limit = std::max(x.reach, x.fat) * twice;

        if (x.same_ends || x.strip)
            limit = std::max(limit, 1e-3);

        if (in_both)
            limit = std::max(limit, held);

        const double off = filler.off_block(old, mid, limit);

        if (off > limit || (!in_both && !x.same_ends && !on_both_faces(b)))
            return 1e300;

        if (is_shared(b))
            x.reach = std::max(x.reach, x.fat) * twice;

        const bool runs_alike = aligned(x);

        if (x.same_ends && (!straight(w) || !straight(x.curve)) && runs_alike)
            x.reach = std::max(x.reach, slant_reach(x.fat));

        if ((off <= x.reach || x.strip) && lies_on(x, runs_alike))
            return off;

        if (runs_alike && rim(b, 0.5) && kept())
            return off;

        return 1e300;
    }
};

/// Return whether a vertex was made to join pieces and only one section of its faces has it.
bool hangs(const DS& ds, const Section& c, int v) {

    const int rv = ds.real(v);
    int held = 0;

    for (size_t k = ds.curves.size();
        k-- > 0 && ds.curves[k].face_a == c.face_a && ds.curves[k].face_b == c.face_b;)
        for (const Pave& p : ds.curves[k].paves)
            if (ds.real(p.vertex) == rv)
                ++held;

    return ds.vertices[rv].joint && held == 1;
}

}

int Filler::existing_block(const PaveBlock& block, bool bounds) const {

    const Section& c = ds.curves[block.curve];
    const bool adrift = hangs(ds, c, block.first.vertex) && hangs(ds, c, block.last.vertex);
    const double held = std::max(tol(block.first.vertex), tol(block.last.vertex)) + ds.fuzzy;
    const PieceMatcher
        matcher{*this, ds, block, bounds, c, *c.world, held, ds.block_point(block, 0.5), adrift};
    int existing = -1;
    double best_off = 1e300;

    for (int f : {c.face_a, c.face_b})
        for (int b : face_blocks(ds.faces[f])) {
            const double off = matcher.distance(b);

            if (off < best_off) {
                existing = b;
                best_off = off;
            }
        }

    return existing;
}

void Filler::new_ends(size_t curve, std::set<int>& ends) const {
    for (size_t i = 0; i + 1 < ds.curves[curve].paves.size(); ++i) {
        const PaveBlock piece = section_piece(curve, i);

        if (covered(piece) || !in_faces(piece) || existing_block(piece, false) >= 0)
            continue;

        ends.insert(piece.first.vertex);
        ends.insert(piece.last.vertex);
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Blocks of sections
// ═══════════════════════════════════════════════════════════════════════════
void Filler::cut_blocks(
    int ia,
    int ib,
    const std::set<int>& ends,
    const std::vector<SectionBound>& bounds
) {
    for (const SectionBound& bound : bounds) {
        const int v = ds.real(bound.pave.vertex);

        if (!ends.count(v) ||
            (!bound.shared_crossing && !in_both_faces(ds, ds.curves[bound.curve], bound.pave.t)))
            continue;

        for (int f : {ia, ib})
            for (int b : face_blocks(ds.faces[f])) {
                const PaveBlock& old = ds.blocks[b];

                if (!cuts_block(*this, old, v))
                    continue;

                cut_stretches.push_back({old.edge, ia + ib - f, old.first.t, old.last.t});
                split_block(b, v);
                ds.vertices[v].joint = false;
            }
    }
}

bool Filler::runs_in_faces(int b, const Section& c) const {

    const PaveBlock& block = ds.blocks[b];

    for (int f : {c.face_a, c.face_b}) {
        const Face& face = ds.faces[f];

        if (!face_has(face, b) &&
            !coincident_on_face(
                block,
                ds.block_curve(block),
                c.tolerance,
                face,
                flat(ds.surface_of(face)),
                false
            ))
            return false;
    }

    return true;
}

namespace {

/// Makes blocks of the pieces of a section.
struct SectionBlocks {
    Filler& filler; // Filler to put them in.
    DS& ds; // Its data structure.
    const Filler::PendingSection& ps; // The section with its twins.
    std::map<int, double>& before; // Tolerances the vertices had.
    const std::set<int>& ends; // Vertices some new edge ends at.
    const std::vector<Filler::SectionBound>& bounds; // Vertices made at the ends of sections.
    const Section& c; // The section curve.
    std::vector<std::pair<int, int>> fused{}; // Twins to merge.

    /// Return whether a vertex was made at the end of a section and no new edge ends at it.
    bool made(int v) const {

        if (ends.count(v))
            return false;

        for (const Filler::SectionBound& bound : bounds)
            if (ds.real(bound.pave.vertex) == v)
                return true;

        return false;
    }

    /// Make a piece a new block and return its index.
    int add(const PaveBlock& piece) {

        const int made_block = static_cast<int>(ds.blocks.size());
        ds.blocks.push_back(piece);
        filler.grow(piece.first.vertex, c.tolerance);
        filler.grow(piece.last.vertex, c.tolerance);

        for (int v : {piece.first.vertex, piece.last.vertex}) {
            for (const std::pair<int, int>& twin : ps.twins)
                if (twin.first == v)
                    fused.push_back(twin);

            before.erase(v);
        }

        return made_block;
    }

    /// Return the block of the faces that stands for a piece, a new one where none does.
    int block_for(const PaveBlock& piece) {

        const int existing = filler.existing_block(piece, true);

        if (existing >= 0)
            return existing;

        if (made(piece.first.vertex) || made(piece.last.vertex)) {
            const int whole = filler.existing_block(piece, false);

            if (whole >= 0 && filler.runs_in_faces(whole, c))
                return whole;
        }

        return add(piece);
    }

    /// Return whether a block runs the way of a piece.
    bool runs_along(const PaveBlock& kept, const PaveBlock& piece) const {

        if (ds.real(kept.first.vertex) != ds.real(kept.last.vertex))
            return ds.real(kept.first.vertex) == ds.real(piece.first.vertex);

        const Point p = c.world->point_at(piece.first.t + 0.25 * (piece.last.t - piece.first.t));

        return ds.block_point(kept, 0.25).distance(p) <= ds.block_point(kept, 0.75).distance(p);
    }

    /// Return whether a block runs so close to a piece that the pcurves of the section fit it.
    bool same(const PaveBlock& kept, const PaveBlock& piece, bool along) const {

        const double reach = 2.0 * (c.tolerance + ds.fuzzy);

        if (filler.key(kept) != filler.key(piece) ||
            !filler.on_block(kept, ds.block_point(piece, 0.5), reach))
            return false;

        const Curve& curve = ds.block_curve(kept);

        for (double s : {0.25, 0.5, 0.75}) {
            double k;

            if (along)
                k = s;
            else
                k = 1.0 - s;

            const Point p = curve.point_at(kept.first.t + k * (kept.last.t - kept.first.t));

            if (!(p.distance(
                c.world->point_at(piece.first.t + s * (piece.last.t - piece.first.t))
            ) <= reach))
                return false;
        }

        return true;
    }

    /// Put a block on both faces with its pcurves.
    void put(int b, const PaveBlock& piece) {

        const std::pair<double, double> range = c.world->domain();
        const std::array<int, 2> faces{c.face_a, c.face_b};
        const std::array<Span, 2> pcurves{
            ranged(
                c.pcurve_a,
                range,
                piece.first.t,
                piece.last.t
            ),
            ranged(
                c.pcurve_b,
                range,
                piece.first.t,
                piece.last.t
            )
        };
        const PaveBlock& kept = ds.blocks[b];
        const bool along = runs_along(kept, piece);
        const bool close = same(kept, piece, along);

        for (int side : {0, 1}) {
            Face& face = ds.faces[faces[side]];

            if (filler.face_has(face, b))
                continue;

            if (!close) {
                add_section(filler, faces[side], b);
                continue;
            }

            face.sc_blocks.push_back(b);

            if (along)
                ds.pcurves[{b, faces[side]}] = pcurves[side];
            else
                ds.pcurves[{b, faces[side]}] = pcurves[side].reversed();
        }
    }
};

}

void Filler::block_section(
    const PendingSection& ps,
    std::map<int, double>& before,
    const std::set<int>& ends,
    const std::vector<SectionBound>& bounds
) {

    const Section& c = ds.curves[ps.curve];
    SectionBlocks blocks{*this, ds, ps, before, ends, bounds, c};

    for (size_t i = 0; i + 1 < c.paves.size(); ++i) {
        const PaveBlock piece = section_piece(ps.curve, i);

        if (covered(piece)) {
            if (!blocks.made(piece.first.vertex) && !blocks.made(piece.last.vertex))
                micro.push_back({piece.first.vertex, piece.last.vertex});
        } else if (in_faces(piece)) {
            blocks.put(blocks.block_for(piece), piece);
        }
    }

    for (const std::pair<int, int>& twin : blocks.fused)
        ds.merge({twin.first, twin.second});
}

namespace {

/// Give every vertex that was not merged the tolerance it had.
void restore_tolerances(DS& ds, const std::map<int, double>& before) {
    for (const std::pair<const int, double>& held : before)
        if (ds.vertices[held.first].sd < 0)
            ds.vertices[held.first].tolerance = held.second;
}

}

void Filler::pave_sections(
    std::vector<PendingSection>& pending,
    const std::vector<int>& candidates,
    const std::vector<int>* ef,
    bool allow_put_ef,
    std::map<int, double>& before,
    std::vector<SectionBound>& bounds,
    std::set<int>& ends
) {

    std::vector<size_t> seen;

    for (PendingSection& ps : pending) {
        std::vector<int> made = bound_vertices(bounds, 0, bounds.size());
        put_curve_paves(
            ps,
            made,
            {made, made},
            ef,
            before
        );
        made.insert(made.begin(), candidates.begin(), candidates.end());
        end_section(
            ps,
            made,
            ef,
            allow_put_ef && pending.size() == 1,
            before,
            bounds
        );
        new_ends(ps.curve, ends);
        seen.push_back(bounds.size());
    }

    for (size_t i = 0; i < pending.size(); ++i) {
        const std::vector<int> later = bound_vertices(bounds, seen[i], bounds.size());
        std::vector<Pave>& paves = ds.curves[pending[i].curve].paves;
        const size_t had = paves.size();
        put_curve_paves(
            pending[i],
            later,
            {later, later},
            ef,
            before
        );

        if (paves.size() == had)
            continue;

        std::sort(paves.begin(), paves.end(), earlier);
        new_ends(pending[i].curve, ends);
    }
}

void Filler::make_sections(
    int ia,
    int ib,
    std::vector<bop_ff::Curve>& curves,
    const std::vector<const Point*>& origins,
    const std::vector<int>* ef,
    bool allow_put_ef,
    bool crossing
) {

    if (curves.empty())
        return;

    std::vector<SectionBound> bounds;
    std::array<std::vector<int>, 2> both;
    const std::vector<int> candidates = section_candidates(
        ia,
        ib,
        ef,
        both
    );
    std::map<int, double> before;
    std::vector<PendingSection> pending;
    pending.reserve(curves.size());

    for (size_t i = 0; i < curves.size(); ++i)
        pending.push_back(prepare_section(
            ia,
            ib,
            curves[i],
            origins[i],
            candidates,
            both,
            ef,
            before
        ));

    for (PendingSection& ps : pending)
        ps.crossing = crossing;

    if (pending.size() > 1)
        filter_paves_on_curves(pending, before);

    std::set<int> ends;
    pave_sections(
        pending,
        candidates,
        ef,
        allow_put_ef,
        before,
        bounds,
        ends
    );
    cut_blocks(
        ia,
        ib,
        ends,
        bounds
    );

    for (const PendingSection& ps : pending)
        block_section(
            ps,
            before,
            ends,
            bounds
        );

    restore_tolerances(ds, before);
}

// ═══════════════════════════════════════════════════════════════════════════
// Sections of different pairs
// ═══════════════════════════════════════════════════════════════════════════
std::vector<int> Filler::active_sections() const {

    std::vector<int> found;

    for (const Face& f : ds.faces)
        for (int b : f.sc_blocks)
            if (b >= 0 && b < static_cast<int>(ds.blocks.size()) && ds.blocks[b].curve >= 0)
                found.push_back(b);

    sort_once(found);

    return found;
}

Box Filler::section_box(int s) const {

    const PaveBlock& b = ds.blocks[s];

    return curve_box(
        ds.block_curve(b),
        b.first.t,
        b.last.t,
        ds.block_tolerance(b)
    );
}

namespace {

/// Return the pcurve of a section block on a face, projected where the face is not one of its own.
Span section_pcurve(const DS& ds, const PaveBlock& b, int f) {

    const Section& c = ds.curves[b.curve];

    if (f == c.face_a && c.pcurve_a)
        return ranged(
            c.pcurve_a,
            c.world->domain(),
            b.first.t,
            b.last.t
        );

    if (f == c.face_b && c.pcurve_b)
        return ranged(
            c.pcurve_b,
            c.world->domain(),
            b.first.t,
            b.last.t
        );

    return owned(project(
        *c.world,
        b.first.t,
        b.last.t,
        ds.surface_of(ds.faces[f]),
        ds.poles(b, f)
    ));
}

/// Put the second half of a section block wherever the whole lay.
void share_halves(DS& ds, int s, int tail) {
    for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f)
        for (std::vector<int>* list : {&ds.faces[f].sc_blocks, &ds.faces[f].in_blocks}) {
            if (!holds_index(*list, s))
                continue;

            list->push_back(tail);

            for (int x : {s, tail})
                ds.pcurves[{x, f}] = section_pcurve(ds, ds.blocks[x], f);
        }
}

}

int Filler::split_section_block(int s, int v, double t) {

    v = ds.real(v);
    const PaveBlock b = ds.blocks[s];
    const int v0 = ds.real(b.first.vertex);
    const int v1 = ds.real(b.last.vertex);

    if (b.curve < 0 || v == v0 || v == v1)
        return -1;

    const double span = b.last.t - b.first.t;

    if (span <= 0.0 || t <= b.first.t + 1e-12 * span || t >= b.last.t - 1e-12 * span ||
        touches_end(*this, b, v))
        return -1;

    const Curve& w = *ds.curves[b.curve].world;
    const double held = ds.block_tolerance(b);

    if (span_covered(
        w,
        held,
        b.first.t,
        v0,
        t,
        v
    ) ||
        span_covered(
            w,
            held,
            t,
            v,
            b.last.t,
            v1
        ))
        return -1;

    const int tail = static_cast<int>(ds.blocks.size());
    ds.blocks[s].last = {v, t};
    ds.blocks.push_back({-1, b.curve, {v, t}, b.last, -1, b.tolerance});
    grow(v, held + w.point_at(t).distance(at(v)));
    share_halves(ds, s, tail);

    return tail;
}

namespace {

/// A test whether two vertices end different sections.
struct OtherSections {
    const std::map<int, std::set<int>>&
        sections; // Sections that end at each vertex, -1 for an edge.

    /// Return whether some section of one is not the only one of the other.
    bool operator()(int v, int w) const {
        return sections.at(v).size() > 1 || sections.at(v) != sections.at(w);
    }
};

/// Return whether a cut comes before another along its block.
bool cut_earlier(const std::pair<double, int>& x, const std::pair<double, int>& y) {
    return x.first < y.first;
}

}

void Filler::fuse_section_ends() {

    std::map<int, std::set<int>> sections;

    for (const Face& f : ds.faces)
        for (int b : f.sc_blocks) {
            const PaveBlock& block = ds.blocks[b];
            int source;

            if (block.curve >= 0)
                source = b;
            else
                source = -1;

            sections[ds.real(block.first.vertex)].insert(source);
            sections[ds.real(block.last.vertex)].insert(source);
        }

    std::vector<int> ends;

    for (const std::pair<const int, std::set<int>>& item : sections)
        ends.push_back(item.first);

    fuse(
        ends,
        ends,
        std::max(ds.fuzzy, confusion),
        OtherSections{sections}
    );
}

void Filler::apply_section_cuts(std::map<int, std::vector<std::pair<double, int>>>& cuts) {
    for (std::pair<const int, std::vector<std::pair<double, int>>>& item : cuts) {
        std::sort(item.second.begin(), item.second.end(), cut_earlier);
        int current = item.first;

        for (const std::pair<double, int>& cut : item.second) {
            const int next = split_section_block(current, cut.second, cut.first);

            if (next >= 0)
                current = next;
        }
    }
}

namespace {

/// Finds where section blocks of different pairs of faces cross.
struct SectionCrosser {

    /// A section block held against another block.
    struct Couple {
        const PaveBlock& a; // First block, of a section.
        const PaveBlock& b; // Second block.
        const Curve& wa; // Curve of the first.
        const Curve& wb; // Curve of the second.
        std::vector<int> faces; // Faces of both blocks.
        double tolerance; // Distance the blocks may lie apart.
    };

    Filler& filler; // Filler that holds the blocks.
    DS& ds; // Its data structure.
    std::map<int, std::vector<std::pair<double, int>>>
        cuts{}; // Places and vertices to cut each block at.
    std::vector<int> made{}; // Vertices made at crossings.
    std::vector<std::pair<int, int>> edge_cuts{}; // Blocks of edges and vertices to cut them at.

    /// Add the crossing of two straight pieces to their parameters.
    void cross_lines(
        const Couple& x,
        const Curve& pa,
        const Curve& pb,
        std::vector<std::array<double, 2>>& found
    ) const {

        const Vector da = pa.x();
        const Vector db = pb.x();
        const Vector w = pa.origin() - pb.origin();
        const double ab = da.dot(db);
        const double denom = 1.0 - ab * ab;

        if (!(denom > 1e-10))
            return;

        const double ua = (ab * w.dot(db) - w.dot(da)) / denom;
        const double ub = (w.dot(db) - ab * w.dot(da)) / denom;
        const std::pair<double, double> a_range = pa.domain();
        const double a0 = a_range.first;
        const double a1 = a_range.second;
        const std::pair<double, double> b_range = pb.domain();
        const double b0 = b_range.first;
        const double b1 = b_range.second;

        if (!(ua >= a0 - x.tolerance && ua <= a1 + x.tolerance && ub >= b0 - x.tolerance &&
            ub <= b1 + x.tolerance))
            return;

        const Point qa = pa.origin() + da * std::clamp(ua, a0, a1);
        const Point qb = pb.origin() + db * std::clamp(ub, b0, b1);

        if (!(qa.distance(qb) <= x.tolerance))
            return;

        const Point mid = qa + (qb - qa) * 0.5;
        found.push_back({
            parameter(
                x.wa,
                mid,
                a0,
                a1
            ),
            parameter(
                x.wb,
                mid,
                b0,
                b1
            )
        });
    }

    /// Add the crossings of two curved pieces to their parameters.
    static void cross_curves(
        const Curve& pa,
        const Curve& pb,
        double tolerance,
        std::vector<std::array<double, 2>>& found
    ) {
        try {
            const NurbsCurve& na = pa.nurbs();
            const NurbsCurve& nb = pb.nurbs();

            if (!nurbs_spans_overlap(na, nb, tolerance))
                return;

            const curve_intersection::Result hits = curve_intersection::intersect(
                na,
                nb,
                tolerance
            );

            for (const curve_intersection::Hit& hit : hits.points)
                if (!hit.tangent)
                    found.push_back({true_parameter(pa, hit.a), true_parameter(pb, hit.b)});
        } catch (const std::exception&) {
            return;
        }
    }

    /// Return whether the blocks share an end that stands for a crossing.
    bool share_end(
        const Couple& x,
        const Point& mid,
        double d,
        bool lines
    ) const {

        const double wide = std::max(ds.block_tolerance(x.a), ds.block_tolerance(x.b)) + 0.5 * d;

        for (int va : {ds.real(x.a.first.vertex), ds.real(x.a.last.vertex)})
            for (int vb : {ds.real(x.b.first.vertex), ds.real(x.b.last.vertex)})
                if (va == vb &&
                    (lines || mid.distance(filler.at(va)) < 10.0 * (wide + filler.tol(va))))
                    return true;

        return false;
    }

    /// Return the vertex at a crossing, one made there where none is.
    int vertex_for(const Couple& x, const Point& mid, double d) {

        std::vector<int> candidates = made;
        add_ends(ds, x.a, candidates);
        add_ends(ds, x.b, candidates);

        for (int f : x.faces) {
            const std::vector<int> on = filler.face_vertices(ds.faces[f]);
            candidates.insert(candidates.end(), on.begin(), on.end());

            for (int b : ds.faces[f].sc_blocks)
                add_ends(ds, ds.blocks[b], candidates);
        }

        const int found = filler.find_vertex(candidates, mid, x.tolerance);
        const double wide = std::max(ds.block_tolerance(x.a), ds.block_tolerance(x.b));

        if (found >= 0) {
            filler.grow(found, mid.distance(filler.at(found)) + wide + 0.5 * d);

            return found;
        }

        const int v = ds.add_vertex(mid, wide + 0.5 * d);
        made.push_back(v);

        return v;
    }

    /// Cut both blocks at a crossing away from their ends, an edge only within the section.
    void place(
        const Couple& x,
        int sa,
        int sb,
        const std::array<double, 2>& at,
        bool lines
    ) {

        const Point qa = x.wa.point_at(at[0]);
        const Point qb = x.wb.point_at(at[1]);
        const double d = qa.distance(qb);

        if (d > x.tolerance)
            return;

        Vector t1 = x.wa.tangent_at(at[0]);
        Vector t2 = x.wb.tangent_at(at[1]);

        if (!t1.normalize_self() || !t2.normalize_self() || t1.cross(t2).magnitude() <= 0.05)
            return;

        const Point mid = qa + (qb - qa) * 0.5;
        const bool near_a = near_end(
            filler,
            x.a,
            mid,
            x.tolerance
        );
        const bool near_b = near_end(
            filler,
            x.b,
            mid,
            x.tolerance
        );

        if ((near_a && (near_b || x.b.curve < 0)) ||
            share_end(
                x,
                mid,
                d,
                lines
            ))
            return;

        for (int f : x.faces)
            if (!lies_in(ds, f, mid))
                return;

        const int v = vertex_for(x, mid, d);

        if (!near_a)
            cuts[sa].push_back({at[0], v});

        if (near_b)
            return;

        if (x.b.curve >= 0)
            cuts[sb].push_back({at[1], v});
        else
            edge_cuts.push_back({sb, v});
    }

    /// Cut two blocks where they cross, by their curves over their ranges.
    void cross_blocks(const Couple& x, int sa, int sb) {

        Curve pa = x.wa;
        Curve pb = x.wb;

        if (!pa.set_domain(x.a.first.t, x.a.last.t) ||
            !pb.set_domain(std::min(x.b.first.t, x.b.last.t), std::max(x.b.first.t, x.b.last.t)))
            return;

        std::vector<std::array<double, 2>> found;

        if (pa.kind() == Curve::Kind::Line && pb.kind() == Curve::Kind::Line)
            cross_lines(
                x,
                pa,
                pb,
                found
            );
        else
            cross_curves(
                pa,
                pb,
                x.tolerance,
                found
            );

        const bool lines = straight(pa) && straight(pb);

        for (const std::array<double, 2>& at : found)
            place(
                x,
                sa,
                sb,
                at,
                lines
            );
    }

    /// Cut a section block and a block of an edge lying in one of its faces where they cross
    /// within the section.
    void cross_inside(int sa, int b) {

        const PaveBlock& a = ds.blocks[sa];
        const PaveBlock& e = ds.blocks[b];
        const Section& c = ds.curves[a.curve];
        const Couple x{
            a,
            e,
            *c.world,
            ds.block_curve(e),
            {c.face_a, c.face_b},
            ds.block_tolerance(a) + ds.block_tolerance(e) + ds.fuzzy
        };

        cross_blocks(x, sa, b);
    }

    /// Cut two section blocks where they cross, if their sections share a face.
    void cross(int sa, int sb) {

        const PaveBlock& a = ds.blocks[sa];
        const PaveBlock& b = ds.blocks[sb];
        const Section& ca = ds.curves[a.curve];
        const Section& cb = ds.curves[b.curve];
        const bool first = ca.face_a == cb.face_a || ca.face_a == cb.face_b;

        if (!first && ca.face_b != cb.face_a && ca.face_b != cb.face_b)
            return;

        const Couple x{
            a,
            b,
            *ca.world,
            *cb.world,
            {ca.face_a, ca.face_b, cb.face_a, cb.face_b},
            ds.block_tolerance(a) + ds.block_tolerance(b) + ds.fuzzy
        };

        cross_blocks(x, sa, sb);
    }
};

/// Return a box tree over boxes.
FlatBvh tree_over(const std::vector<Box>& boxes) {

    std::vector<FlatBvh::Item> items;
    items.reserve(boxes.size());

    for (size_t i = 0; i < boxes.size(); ++i)
        items.push_back({boxes[i].lo, boxes[i].hi, static_cast<int>(i)});

    FlatBvh tree;
    tree.build(std::move(items));

    return tree;
}

}

void Filler::intersect_section_blocks() {

    const std::vector<int> sections = active_sections();
    std::vector<Box> boxes;

    for (int s : sections)
        boxes.push_back(section_box(s));

    const FlatBvh tree = tree_over(boxes);
    SectionCrosser crosser{*this, ds};
    std::vector<int> hits;

    for (size_t i = 0; i < sections.size(); ++i) {
        hits.clear();
        tree.query_box(
            boxes[i].lo,
            boxes[i].hi,
            ds.fuzzy,
            Collect{hits}
        );
        std::sort(hits.begin(), hits.end());

        for (int j : hits) {
            if (static_cast<size_t>(j) <= i || !boxes[i].overlaps(boxes[j], ds.fuzzy))
                continue;

            if (ds.blocks[sections[i]].curve != ds.blocks[sections[j]].curve)
                crosser.cross(sections[i], sections[j]);
        }

        const Section& c = ds.curves[ds.blocks[sections[i]].curve];
        std::vector<int> inside = ds.faces[c.face_a].in_blocks;
        inside.insert(
            inside.end(),
            ds.faces[c.face_b].in_blocks.begin(),
            ds.faces[c.face_b].in_blocks.end()
        );
        sort_once(inside);

        for (int b : inside)
            if (boxes[i].overlaps(section_box(b), ds.fuzzy))
                crosser.cross_inside(sections[i], b);
    }

    apply_section_cuts(crosser.cuts);
    cut_edge_blocks(crosser.edge_cuts);
}

void Filler::cut_edge_blocks(const std::vector<std::pair<int, int>>& cuts) {

    for (const std::pair<int, int>& cut : cuts) {
        const std::vector<int> blocks = ds.edges[ds.blocks[cut.first].edge].blocks;

        for (int b : blocks)
            if (cuts_block(*this, ds.blocks[b], cut.second)) {
                split_block(b, cut.second);
                break;
            }
    }
}

namespace {

/// Find where a vertex lies along a section block and in both its faces, false where it does not.
bool lies_along(
    const Filler& filler,
    const PaveBlock& b,
    int v,
    double& t
) {

    const DS& ds = filler.ds;

    if (v == ds.real(b.first.vertex) || v == ds.real(b.last.vertex))
        return false;

    const Curve& w = ds.block_curve(b);
    t = parameter(
        w,
        filler.at(v),
        b.first.t,
        b.last.t
    );

    if (!(w.point_at(t).distance(filler.at(v)) <= filler.tol(v) + ds.block_tolerance(b) + ds.fuzzy))
        return false;

    if (b.curve < 0)
        return true;

    return lies_in(ds, ds.curves[b.curve].face_a, filler.at(v)) &&
        lies_in(ds, ds.curves[b.curve].face_b, filler.at(v));
}

}

void Filler::split_section_t_junctions() {

    const std::vector<int> sections = active_sections();
    std::vector<Box> boxes;
    std::vector<int> vertices;

    for (int s : sections) {
        boxes.push_back(section_box(s));
        add_ends(ds, ds.blocks[s], vertices);
    }

    sort_once(vertices);
    const FlatBvh tree = tree_over(boxes);
    std::map<int, std::vector<std::pair<double, int>>> cuts;
    std::vector<int> hits;

    for (int v : vertices) {
        Box ball;
        ball.add(at(v), tol(v));
        hits.clear();
        tree.query_box(
            ball.lo,
            ball.hi,
            ds.fuzzy,
            Collect{hits}
        );
        std::sort(hits.begin(), hits.end());

        for (int i : hits) {
            double t = 0.0;

            if (lies_along(
                *this,
                ds.blocks[sections[i]],
                v,
                t
            ))
                cuts[sections[i]].push_back({t, v});
        }
    }

    apply_section_cuts(cuts);
}

namespace {

/// Put one section block in the place of another that lies on it.
void replace_section(Filler& filler, int kept, int gone) {

    DS& ds = filler.ds;
    const PaveBlock& other = ds.blocks[gone];
    PaveBlock& block = ds.blocks[kept];
    const Curve& curve = ds.block_curve(block);

    for (double k : {0.25, 0.5, 0.75}) {
        const Point p = ds.block_point(other, k);
        const double off = curve
            .point_at(parameter(
                curve,
                p,
                block.first.t,
                block.last.t
            ))
            .distance(p);
        block.tolerance = std::max(block.tolerance, ds.block_tolerance(other) + off);
    }

    filler.grow(block.first.vertex, ds.block_tolerance(block));
    filler.grow(block.last.vertex, ds.block_tolerance(block));

    for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f) {
        std::vector<int>& list = ds.faces[f].sc_blocks;
        const std::vector<int>::iterator found = std::find(list.begin(), list.end(), gone);

        if (found == list.end())
            continue;

        list.erase(found);
        ds.pcurves.erase({gone, f});
        add_section(filler, f, kept);
    }
}

}

void Filler::unify_coincident_sections() {

    std::map<std::pair<int, int>, std::vector<int>> by_ends;

    for (int s : active_sections())
        if (ds.real(ds.blocks[s].first.vertex) != ds.real(ds.blocks[s].last.vertex))
            by_ends[key(ds.blocks[s])].push_back(s);

    std::vector<bool> gone(ds.blocks.size(), false);

    for (const std::pair<const std::pair<int, int>, std::vector<int>>& item : by_ends) {
        const std::vector<int>& list = item.second;

        for (size_t i = 0; i < list.size(); ++i)
            for (size_t j = i + 1; j < list.size() && !gone[list[i]]; ++j) {
                if (gone[list[j]])
                    continue;

                const PaveBlock& a = ds.blocks[list[i]];
                const PaveBlock& b = ds.blocks[list[j]];
                double spare = 0.0;

                if (a.curve != b.curve && alike(a, b))
                    spare = 2.0 * std::max(tol(item.first.first), tol(item.first.second));

                if (!coincide(
                    a,
                    b,
                    ds.block_tolerance(a) + ds.block_tolerance(b) + ds.fuzzy + spare
                ))
                    continue;

                gone[list[j]] = true;
                replace_section(*this, list[i], list[j]);
            }
    }
}

void Filler::post_treat_ff() {

    if (active_sections().empty())
        return;

    intersect_section_blocks();
    split_section_t_junctions();
    unify_coincident_sections();
}

// ═══════════════════════════════════════════════════════════════════════════
// Sections along edges
// ═══════════════════════════════════════════════════════════════════════════
bool Filler::lies_on_all(int b, const std::vector<int>& faces, double tolerance) const {

    const PaveBlock& block = ds.blocks[b];
    const double reach = tolerance + ds.block_tolerance(block) + ds.fuzzy;

    for (int f : faces) {
        if (face_has(ds.faces[f], b))
            continue;

        for (double k : {0.25, 0.5, 0.75})
            if (ds.surface_of(ds.faces[f]).distance(ds.block_point(block, k)) > reach)
                return false;
    }

    return true;
}

namespace {

/// Return the edge block of some faces that is one with a piece of a section, -1 for none.
int edge_along(const Filler& filler, const PaveBlock& piece, const std::vector<int>& holders) {

    const DS& ds = filler.ds;
    const Section& c = ds.curves[piece.curve];

    for (int f : holders)
        for (int b : filler.face_blocks(ds.faces[f])) {
            const PaveBlock& old = ds.blocks[b];

            if (old.edge < 0 || ds.edges[old.edge].degenerated ||
                filler.key(old) != filler.key(piece) ||
                !filler.lies_on_all(b, holders, c.tolerance))
                continue;

            if ((straight(*c.world) && straight(ds.block_curve(old))) || !filler.alike(piece, old))
                continue;

            if (filler.coincide(
                piece,
                old,
                c.tolerance + ds.block_tolerance(old) + ds.fuzzy + filler.slack(piece, old)
            ))
                return b;
        }

    return -1;
}

}

void Filler::force_sections() {
    for (size_t s = 0; s < ds.blocks.size(); ++s) {
        const PaveBlock piece = ds.blocks[s];

        if (piece.curve < 0 || piece.first.vertex == piece.last.vertex)
            continue;

        std::vector<int> holders;

        for (int f = 0; f < static_cast<int>(ds.faces.size()); ++f)
            if (holds_index(ds.faces[f].sc_blocks, static_cast<int>(s)))
                holders.push_back(f);

        const int found = edge_along(*this, piece, holders);

        if (found < 0)
            continue;

        PaveBlock& kept = ds.blocks[found];
        const Curve& curve = ds.block_curve(kept);

        for (double k : {0.25, 0.5, 0.75}) {
            const Point p = ds.block_point(piece, k);
            kept.tolerance = std::max(
                kept.tolerance,
                curve
                    .point_at(parameter(
                        curve,
                        p,
                        kept.first.t,
                        kept.last.t
                    ))
                    .distance(p)
            );
        }

        for (int f : holders) {
            drop_section(ds, f, static_cast<int>(s));
            add_section(*this, f, found);
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Tolerances of vertices
// ═══════════════════════════════════════════════════════════════════════════
namespace {

/// Raise what each vertex needs to the blocks that end at it.
void need_blocks(const Filler& filler, std::vector<double>& need) {

    const DS& ds = filler.ds;

    for (const PaveBlock& b : ds.blocks) {
        if (ds.degenerated(b))
            continue;

        for (const Pave& p : {b.first, b.last}) {
            const double off = filler.at(p.vertex).distance(ds.block_curve(b).point_at(p.t)) +
                ds.block_tolerance(b);
            need[ds.real(p.vertex)] = std::max(need[ds.real(p.vertex)], off);
        }
    }
}

/// Raise what each vertex needs to the pcurves that end at it.
void need_pcurves(const Filler& filler, std::vector<double>& need) {

    const DS& ds = filler.ds;

    for (const std::pair<const std::pair<int, int>, Span>& item : ds.pcurves) {
        const PaveBlock& b = ds.blocks[item.first.first];
        const Surface& s = ds.surface_of(ds.faces[item.first.second]);
        const std::array<int, 2> ends{ds.real(b.first.vertex), ds.real(b.last.vertex)};

        for (int side : {0, 1}) {
            const Point uv = item.second.at(static_cast<double>(side));
            const double off = filler.at(ends[side]).distance(s.point_at(uv[0], uv[1]));
            need[ends[side]] = std::max(need[ends[side]], off);
        }
    }
}

}

void Filler::correct_tolerances(const std::vector<double>& held) {

    std::vector<int> ends;

    for (const PaveBlock& b : ds.blocks)
        if (b.curve >= 0 && ds.curves[b.curve].reduced < ds.curves[b.curve].tolerance)
            add_ends(ds, b, ends);

    if (ends.empty())
        return;

    for (Section& c : ds.curves)
        c.tolerance = c.reduced;

    std::vector<double> need(ds.vertices.size(), confusion);
    std::copy(held.begin(), held.end(), need.begin());

    for (const Vertex& v : ds.vertices)
        if (v.sd >= 0)
            need[ds.real(v.sd)] = 1e300;

    need_blocks(*this, need);
    need_pcurves(*this, need);

    for (int v : ends)
        ds.vertices[v].tolerance = std::min(ds.vertices[v].tolerance, need[v]);
}

}
