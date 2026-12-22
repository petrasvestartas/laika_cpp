#include "brep_draft.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_edge_frame.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_tweak.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace laika_cpp::brep_draft {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Half spaces
// ═══════════════════════════════════════════════════════════════════════════
/// Half space a planar face bounds.
struct Bound {
    Vector n; // Outward unit normal.
    Point o; // Point of the plane.

    /// Return the signed distance of a point, positive outside.
    double side(const Point& q) const {
        return n.dot(q - o);
    }
};

/// Convex solid as an intersection of half spaces, some of which must keep a face.
struct Polyhedron {
    std::vector<Bound> bounds; // Half spaces.
    std::vector<int> must_keep; // Bounds that must keep a face.
};

/// Return whether two half spaces are one.
bool same_bound(const Bound& a, const Bound& b, double tol) {
    return a.n.dot(b.n) > 1.0 - 1e-11 && std::abs(a.n.dot(a.o - b.o)) <= 10.0 * tol;
}

/// Return a unit vector square to n.
Vector perp_unit(const Vector& n) {

    Vector ref(0, 0, 1);

    if (std::abs(n[0]) <= std::abs(n[1]) && std::abs(n[0]) <= std::abs(n[2]))
        ref = Vector(1, 0, 0);
    else if (std::abs(n[1]) <= std::abs(n[2]))
        ref = Vector(0, 1, 0);

    return (ref - n * ref.dot(n)).normalized();
}

/// Return the distinct half spaces, with the index each bound maps to in rep.
std::vector<Bound> distinct_bounds(
    const std::vector<Bound>& bounds,
    double tol,
    std::vector<int>& rep
) {

    std::vector<Bound> uniq;

    for (const Bound& bound : bounds) {
        size_t j = 0;

        while (j < uniq.size() && !same_bound(bound, uniq[j], tol))
            ++j;

        if (j == uniq.size())
            uniq.push_back(bound);

        rep.push_back(static_cast<int>(j));
    }

    return uniq;
}

/// Return the part of a ring inside a half space.
std::vector<Point> clipped_ring(const std::vector<Point>& ring, const Bound& g) {

    std::vector<Point> kept;
    kept.reserve(ring.size() + 1);

    for (size_t m = 0; m < ring.size(); ++m) {
        const Point& a = ring[m];
        const Point& b = ring[(m + 1) % ring.size()];
        const double ha = g.side(a);
        const double hb = g.side(b);

        if (ha <= 0.0)
            kept.push_back(a);

        if ((ha < 0.0 && hb > 0.0) || (ha > 0.0 && hb < 0.0))
            kept.push_back(a + (b - a) * (ha / (ha - hb)));
    }

    return kept;
}

/// Return the face of half space i in the intersection of all, empty where it has none.
std::vector<Point> face_ring(
    const std::vector<Bound>& bounds,
    size_t i,
    const Point& center,
    double reach,
    double tol
) {

    const Bound& h = bounds[i];
    const Vector ux = perp_unit(h.n);
    const Vector uy = h.n.cross(ux);
    const Point o = center - h.n * h.side(center);
    std::vector<Point> ring{
        o - ux * reach - uy * reach,
        o + ux * reach - uy * reach,
        o + ux * reach + uy * reach,
        o - ux * reach + uy * reach
    };

    for (size_t j = 0; j < bounds.size() && !ring.empty(); ++j) {
        if (j == i)
            continue;

        const Bound& g = bounds[j];

        if (h.n.dot(g.n) <= 1.0 - 1e-11)
            ring = clipped_ring(ring, g);
        else if (g.n.dot(h.o - g.o) > 10.0 * tol)
            ring.clear();
    }

    return ring;
}

/// Return the ring without coincident neighbors.
std::vector<Point> clean_ring(const std::vector<Point>& ring, double tol) {

    std::vector<Point> clean;

    for (const Point& q : ring)
        if (clean.empty() || clean.back().distance(q) > 10.0 * tol)
            clean.push_back(q);

    if (clean.size() >= 3 && clean.front().distance(clean.back()) <= 10.0 * tol)
        clean.pop_back();

    return clean;
}

/// Return whether a planar ring bounds an area.
bool has_area(const std::vector<Point>& ring, double tol) {

    if (ring.size() < 3)
        return false;

    Vector area(0, 0, 0);

    for (size_t m = 1; m + 1 < ring.size(); ++m)
        area += (ring[m] - ring[0]).cross(ring[m + 1] - ring[0]);

    return 0.5 * area.magnitude() > 100.0 * tol * tol;
}

/// Build the solid of a polyhedron, false where it is not valid or loses a face it must keep.
bool build_polyhedron(
    const Polyhedron& given,
    const Point& center,
    double reach,
    double tol,
    BRep& out
) {

    std::vector<int> rep;
    const std::vector<Bound> uniq = distinct_bounds(given.bounds, tol, rep);
    std::vector<bool> has_face(uniq.size(), false);
    std::vector<BRep> sheets;

    for (size_t i = 0; i < uniq.size(); ++i) {
        const std::vector<Point> ring = face_ring(
            uniq,
            i,
            center,
            reach,
            tol
        );
        const std::vector<Point> clean = clean_ring(ring, tol);

        if (!has_area(clean, tol))
            continue;

        has_face[i] = true;
        sheets.push_back(brep_sweep::face(brep_sweep::polygon(clean), {}, tol));
    }

    if (sheets.size() < 4)
        return false;

    for (int index : given.must_keep)
        if (!has_face[rep[index]])
            return false;

    try {
        out = brep_sew::solid(sheets, tol);
        return out.is_solid() && brep_check::check(out).valid();
    } catch (const std::exception&) {
        return false;
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Plane polygons
// ═══════════════════════════════════════════════════════════════════════════
/// Point or vector in the neutral plane.
struct Vec2 {
    double x = 0.0; // First coordinate.
    double y = 0.0; // Second coordinate.

    /// Return the difference of two vectors.
    Vec2 operator-(const Vec2& other) const {
        return {x - other.x, y - other.y};
    }

    /// Return the cross product with another vector.
    double cross(const Vec2& other) const {
        return x * other.y - y * other.x;
    }

    /// Return the dot product with another vector.
    double dot(const Vec2& other) const {
        return x * other.x + y * other.y;
    }

    /// Return the length.
    double length() const {
        return std::hypot(x, y);
    }
};

/// Polygon in the neutral plane with the half space of the wall over each side.
struct Polygon {
    std::vector<Vec2> pts; // Corners in order.
    std::vector<Bound> bounds; // Wall from each corner to the next.

    /// Return the number of corners.
    size_t size() const {
        return pts.size();
    }

    /// Append a corner with the wall that leaves it.
    void add(const Vec2& point, const Bound& bound) {
        pts.push_back(point);
        bounds.push_back(bound);
    }

    /// Append the corners of another polygon from one index up to another, around its end.
    void add_range(const Polygon& other, size_t from, size_t to) {
        for (size_t i = from; i != to; i = (i + 1) % other.size())
            add(other.pts[i], other.bounds[i]);
    }

    /// Return the side that leaves corner i.
    Vec2 side(size_t i) const {
        return pts[(i + 1) % size()] - pts[i];
    }

    /// Return the signed area.
    double area() const {

        double sum = 0.0;

        for (size_t i = 0; i < size(); ++i)
            sum += 0.5 * pts[i].cross(pts[(i + 1) % size()]);

        return sum;
    }
};

/// Meeting of a ray with a side of a polygon.
struct RayMeeting {
    size_t side = 0; // Corner the side leaves.
    double u = 0.0; // Fraction along the side.
    Vec2 point; // Meeting point.
};

/// Return whether corner i lies straight between two sides on one wall.
bool is_straight_corner(const Polygon& q, size_t i, double tol) {

    const size_t prev = (i + q.size() - 1) % q.size();
    const Vec2 e0 = q.side(prev);
    const Vec2 e1 = q.side(i);

    if (std::abs(e0.cross(e1)) > 1e-9 * e0.length() * e1.length() || e0.dot(e1) <= 0.0)
        return false;

    return same_bound(q.bounds[prev], q.bounds[i], tol);
}

/// Return the polygon without short sides and straight corners.
Polygon simplified(const Polygon& in, double tol) {

    Polygon q;

    for (size_t i = 0; i < in.size(); ++i)
        if (in.side(i).length() > 10.0 * tol)
            q.add(in.pts[i], in.bounds[i]);

    size_t i = 0;

    while (i < q.size() && q.size() >= 3) {
        if (!is_straight_corner(q, i, tol)) {
            ++i;
            continue;
        }

        q.pts.erase(q.pts.begin() + static_cast<std::ptrdiff_t>(i));
        q.bounds.erase(q.bounds.begin() + static_cast<std::ptrdiff_t>(i));
        i = 0;
    }

    return q;
}

/// Return the first reflex corner, or the corner count where there is none.
size_t reflex_corner(const Polygon& q) {

    for (size_t i = 0; i < q.size(); ++i) {
        const Vec2 e0 = q.side((i + q.size() - 1) % q.size());
        const Vec2 e1 = q.side(i);

        if (e0.cross(e1) < -1e-9 * e0.length() * e1.length())
            return i;
    }

    return q.size();
}

/// Find the first side a ray from corner r leaves through, false where there is none.
bool ray_meeting(
    const Polygon& q,
    size_t r,
    const Vec2& dir,
    double tol,
    RayMeeting& hit
) {

    const size_t prev = (r + q.size() - 1) % q.size();
    double nearest = 1e300;

    for (size_t j = 0; j < q.size(); ++j) {
        if (j == prev || j == r)
            continue;

        const Vec2 e = q.side(j);
        const double denom = dir.cross(e);

        if (denom <= 1e-12 * e.length())
            continue;

        const Vec2 diff = q.pts[j] - q.pts[r];
        const double t = diff.cross(e) / denom;
        const double u = diff.cross(dir) / denom;

        if (t > 10.0 * tol && u >= -1e-7 && u <= 1.0 + 1e-7 && t < nearest) {
            nearest = t;
            hit.side = j;
            hit.u = std::clamp(u, 0.0, 1.0);
            hit.point = {q.pts[r].x + dir.x * t, q.pts[r].y + dir.y * t};
        }
    }

    return nearest < 1e300;
}

/// Return the unit direction from one corner to another.
Vec2 direction(const Vec2& from, const Vec2& to) {

    const Vec2 v = to - from;

    return {v.x / v.length(), v.y / v.length()};
}

/// Return the polygon cut off by the side before a reflex corner run on to a meeting.
Polygon part_before(const Polygon& q, size_t prev, const RayMeeting& hit) {

    Polygon part;
    part.add(q.pts[prev], q.bounds[prev]);

    if (hit.u <= 1e-7)
        part.add(q.pts[hit.side], q.bounds[hit.side]);
    else if (hit.u < 1.0 - 1e-7)
        part.add(hit.point, q.bounds[hit.side]);

    part.add_range(q, (hit.side + 1) % q.size(), prev);

    return part;
}

/// Return the polygon cut off by the side after reflex corner r run back to a meeting.
Polygon part_after(const Polygon& q, size_t r, const RayMeeting& hit) {

    const size_t next = (r + 1) % q.size();
    const size_t after = (hit.side + 1) % q.size();
    Vec2 start = hit.point;
    size_t stop = after;

    if (hit.u <= 1e-7) {
        start = q.pts[hit.side];
        stop = hit.side;
    } else if (hit.u >= 1.0 - 1e-7) {
        start = q.pts[after];
    }

    Polygon part;
    part.add(start, q.bounds[r]);
    part.add_range(q, next, stop);

    if (hit.u > 1e-7 && hit.u < 1.0 - 1e-7)
        part.add(q.pts[hit.side], q.bounds[hit.side]);

    return part;
}

/// Cover a polygon by convex ones, cut at its reflex corners, false where that fails.
bool cover_convex(
    const Polygon& raw,
    int depth,
    double tol,
    std::vector<Polygon>& out
) {

    if (depth > 16)
        return false;

    const Polygon cur = simplified(raw, tol);

    if (cur.size() < 3)
        return false;

    const size_t r = reflex_corner(cur);

    if (r == cur.size()) {
        if (cur.area() > 100.0 * tol * tol)
            out.push_back(cur);

        return true;
    }

    const size_t prev = (r + cur.size() - 1) % cur.size();
    const size_t next = (r + 1) % cur.size();
    RayMeeting ahead;
    RayMeeting behind;
    const bool ahead_met = ray_meeting(
        cur,
        r,
        direction(cur.pts[prev], cur.pts[r]),
        tol,
        ahead
    );
    const bool behind_met = ray_meeting(
        cur,
        r,
        direction(cur.pts[next], cur.pts[r]),
        tol,
        behind
    );

    if (!ahead_met || !behind_met)
        return false;

    const bool before = cover_convex(
        part_before(cur, prev, ahead),
        depth + 1,
        tol,
        out
    );

    return before && cover_convex(
        part_after(cur, r, behind),
        depth + 1,
        tol,
        out
    );
}

/// Return whether every corner of a polygon lies in a convex one.
bool is_covered(const Polygon& part, const Polygon& container, double tol) {

    for (const Vec2& q : part.pts) {
        for (size_t i = 0; i < container.size(); ++i) {
            const Vec2 e = container.side(i);

            if (e.cross(q - container.pts[i]) < -10.0 * tol * e.length())
                return false;
        }
    }

    return true;
}

/// Return the polygons that lie in no other.
std::vector<Polygon> without_covered(const std::vector<Polygon>& pieces, double tol) {

    std::vector<bool> drop(pieces.size(), false);

    for (size_t i = 0; i < pieces.size(); ++i)
        for (size_t j = 0; j < pieces.size() && !drop[i]; ++j)
            if (i != j && !drop[j] && is_covered(pieces[i], pieces[j], tol))
                drop[i] = true;

    std::vector<Polygon> kept;

    for (size_t i = 0; i < pieces.size(); ++i)
        if (!drop[i])
            kept.push_back(pieces[i]);

    return kept;
}

// ═══════════════════════════════════════════════════════════════════════════
// Closing over vanishing faces
// ═══════════════════════════════════════════════════════════════════════════
/// Draft of a planar solid standing on the neutral plane whose faces may vanish.
struct ClosingDraft {
    const BRep& solid; // Solid to draft.
    const std::map<int, Surface>& surfaces; // Drafted surface of each leaning face.
    Vector pull; // Unit pull direction.
    Point neutral; // Point of the neutral plane.
    double tol; // Tolerance of the result.
    std::vector<Bound> before{}; // Half space of each face.
    std::vector<Bound> after{}; // Half space of each face once drafted.
    int base = -1; // Face in the neutral plane.
    int top = -1; // Face across the pull at the other end.
    Point center{0, 0, 0}; // Mean of the vertices.
    double reach = 0.0; // Size that holds every drafted face.

    /// Return the edge uses of a face with one wire.
    const std::vector<BRepRef>& face_edges(int f) const {
        return solid.m_wires[solid.m_faces[f].wires[0].index].edges;
    }

    /// Return whether the solid is one shell of a few faces between straight edges.
    bool is_polyhedral() const {

        const int count = solid.face_count();

        if (solid.solid_count() != 1 || solid.m_solids[0].shells.size() != 1)
            return false;

        if (count < 4 || count > 64)
            return false;

        for (int e = 0; e < solid.edge_count(); ++e) {
            if (solid.m_edges[e].degenerated)
                continue;

            if (solid.m_edges[e].curve_3d_index < 0)
                return false;

            if (solid.edge_curve(e).kind() != Curve::Kind::Line)
                return false;
        }

        return true;
    }

    /// Set the half spaces, false where a face is not plane or a drafted one leans outward.
    bool find_bounds() {

        for (int f = 0; f < solid.face_count(); ++f) {
            const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];

            if (solid.m_faces[f].wires.size() != 1 || s.kind() != Surface::Kind::Plane)
                return false;

            double sign = -1.0;

            if (solid.face_orientation(f) == BRepOrientation::Forward)
                sign = 1.0;

            before.push_back({s.normal_at(0, 0) * sign, s.origin()});
            after.push_back(before[f]);
            const auto it = surfaces.find(f);

            if (it == surfaces.end())
                continue;

            after[f] = {it->second.normal_at(0, 0) * sign, it->second.origin()};

            if (after[f].n.dot(pull) <= before[f].n.dot(pull) + 1e-12)
                return false;
        }

        return true;
    }

    /// Return whether every edge of a face starts in the neutral plane.
    bool is_on_neutral(int f) const {

        for (const BRepRef& r : face_edges(f)) {
            const Point& start = solid.m_vertices[solid.m_edges[r.index].start_vertex].point;

            if (std::abs((start - neutral).dot(pull)) > 10.0 * tol)
                return false;
        }

        return true;
    }

    /// Find the undrafted face in the neutral plane that looks against the pull.
    bool find_base() {

        for (int f = 0; f < solid.face_count() && base < 0; ++f) {
            const bool level = before[f].n.dot(pull) <= -1.0 + 1e-7;

            if (!surfaces.count(f) && level && is_on_neutral(f))
                base = f;
        }

        return base >= 0;
    }

    /// Measure the mean of the vertices and the size that holds every drafted face.
    void measure() {

        for (const BRepVertex& v : solid.m_vertices) {
            const Vector at(v.point[0], v.point[1], v.point[2]);
            center += at * (1.0 / solid.vertex_count());
        }

        double radius = 1.0;

        for (const BRepVertex& v : solid.m_vertices)
            radius = std::max(radius, v.point.distance(center));

        reach = 4.0 * radius + 10.0;
    }

    /// Return whether every vertex lies inside every half space.
    bool is_convex() const {

        for (const Bound& bound : before)
            for (const BRepVertex& v : solid.m_vertices)
                if (bound.side(v.point) > 10.0 * tol)
                    return false;

        return true;
    }

    /// Return whether a face shares an edge with the base.
    bool touches_base(int f) const {

        for (const BRepRef& r : face_edges(f))
            for (const BRepRef& use : face_edges(base))
                if (use.index == r.index)
                    return true;

        return false;
    }

    /// Build the draft of a convex solid from its half spaces.
    bool build_convex(BRep& out) const {

        Polyhedron given{after, {base}};

        for (const std::pair<const int, Surface>& entry : surfaces) {
            if (!touches_base(entry.first))
                return false;

            given.must_keep.push_back(entry.first);
        }

        return build_polyhedron(
            given,
            center,
            reach,
            tol,
            out
        );
    }

    /// Find the one undrafted face across the pull, false where another is not upright.
    bool find_top() {

        for (int f = 0; f < solid.face_count(); ++f) {
            if (f == base)
                continue;

            const double lean = before[f].n.dot(pull);

            if (!surfaces.count(f) && lean >= 1.0 - 1e-7) {
                if (top >= 0)
                    return false;

                top = f;
            } else if (std::abs(lean) > 1e-6) {
                return false;
            }
        }

        return top >= 0 && (before[top].o - neutral).dot(pull) > 10.0 * tol;
    }

    /// Return the last face beside an edge other than the base, or -1.
    int wall_at(const BRepRef& edge) const {

        int wall = -1;

        for (const BRepRef& face : solid.edge_faces(edge.index))
            if (face.index != base)
                wall = face.index;

        return wall;
    }

    /// Read the outline of the base with its walls, counterclockwise about the pull.
    bool find_outline(Polygon& outline) const {

        const Vector ux = perp_unit(pull);
        const Vector uy = pull.cross(ux);
        Polygon read;

        for (const BRepRef& r : solid.wire_edges(solid.m_faces[base].wires[0])) {
            const BRepEdge& e = solid.m_edges[r.index];

            if (e.degenerated)
                continue;

            int start = e.end_vertex;

            if (r.orientation == BRepOrientation::Forward)
                start = e.start_vertex;

            const Vector d = solid.m_vertices[start].point - neutral;
            const int wall = wall_at(r);

            if (wall < 0)
                return false;

            read.add({d.dot(ux), d.dot(uy)}, after[wall]);
        }

        const size_t m = read.size();

        if (m < 3)
            return false;

        const double area = read.area();

        if (std::abs(area) <= 100.0 * tol * tol)
            return false;

        if (area > 0.0) {
            outline = std::move(read);
            return true;
        }

        for (size_t k = 0; k < m; ++k)
            outline.add(read.pts[m - 1 - k], read.bounds[(2 * m - 2 - k) % m]);

        return true;
    }

    /// Build the draft of a prism as the union of the drafts over convex parts of its base.
    bool build_prism(BRep& out) const {

        Polygon outline;
        std::vector<Polygon> pieces;

        if (!find_outline(outline))
            return false;

        const bool covered = cover_convex(
            outline,
            0,
            tol,
            pieces
        );

        if (!covered)
            return false;

        std::vector<BRep> roofs;

        for (const Polygon& piece : without_covered(pieces, tol)) {
            Polyhedron given{{after[base], after[top]}, {0}};

            for (const Bound& wall : piece.bounds) {
                given.must_keep.push_back(static_cast<int>(given.bounds.size()));
                given.bounds.push_back(wall);
            }

            BRep roof;
            const bool built = build_polyhedron(
                given,
                center,
                reach,
                tol,
                roof
            );

            if (!built)
                return false;

            roofs.push_back(std::move(roof));
        }

        return unite(roofs, out);
    }

    /// Unite solids into one valid solid, false where that fails.
    bool unite(const std::vector<BRep>& parts, BRep& out) const {

        if (parts.empty())
            return false;

        BRep sum = parts[0];

        for (size_t i = 1; i < parts.size(); ++i) {
            bop::Report report;
            sum = bop::apply(
                sum,
                parts[i],
                bop::Operation::Union,
                0.0,
                &report
            );

            if (!report.failure.empty() || !sum.is_solid())
                return false;
        }

        if (!brep_check::check(sum).valid())
            return false;

        out = std::move(sum);

        return true;
    }

    /// Build the draft, false where the solid is not of this kind or none remains.
    bool build(BRep& out) {

        if (!is_polyhedral() || !find_bounds() || !find_base())
            return false;

        measure();

        if (is_convex())
            return build_convex(out);

        return find_top() && build_prism(out);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Drafted geometry
// ═══════════════════════════════════════════════════════════════════════════
/// Return a plane turned about its line in the neutral plane to lean by the angle.
Surface drafted_plane(
    const Surface& s,
    double out,
    const Vector& p,
    const Point& neutral,
    double angle
) {

    const Vector n = s.normal_at(0, 0) * out;
    const Vector line = p.cross(n);
    brep_edge_frame::require(
        line.magnitude() > 1e-9,
        "A plane square to the pull is not drafted"
    );
    const Vector l = line.normalized();
    const Vector level = l.cross(p);
    const Vector up = l.cross(n);
    const Point o = s.origin();
    const Point on = o + up * ((neutral - o).dot(p) / up.dot(p));
    const double turn = angle - std::atan2(n.dot(p), n.dot(level));
    const Xform there = Xform::translation(on[0], on[1], on[2]);
    const Xform back = Xform::translation(-on[0], -on[1], -on[2]);

    return s.transformed(there * (Xform::rotation(l, -turn) * back));
}

/// Return the cone through the circle of a cylinder in the neutral plane.
Surface drafted_cylinder(
    const Surface& s,
    double out,
    const Vector& p,
    const Point& neutral,
    double angle
) {

    const double along = s.z().dot(p);
    brep_edge_frame::require(
        std::abs(std::abs(along) - 1.0) < 1e-12 && s.right_handed(),
        "A cylinder is drafted where its axis lies along the pull"
    );
    const double h = (neutral - s.origin()).dot(s.z());

    return Surface::cone(
        s.origin() + s.z() * h,
        s.z(),
        s.x(),
        s.radius(),
        -out * along * angle
    );
}

/// Return the drafted surface of every face to draft.
std::map<int, Surface> drafted_surfaces(
    const BRep& solid,
    const std::vector<int>& faces,
    const Vector& p,
    const Point& neutral,
    double angle
) {

    std::map<int, Surface> surfaces;

    for (int f : faces) {
        brep_edge_frame::require(
            f >= 0 && f < solid.face_count(),
            "A face to draft is not of the solid"
        );
        const Surface& s = solid.m_surfaces[solid.m_faces[f].surface_index];
        double out = -1.0;

        if (solid.face_orientation(f) == BRepOrientation::Forward)
            out = 1.0;

        if (s.kind() == Surface::Kind::Plane)
            surfaces[f] = drafted_plane(
                s,
                out,
                p,
                neutral,
                angle
            );
        else if (s.kind() == Surface::Kind::Cylinder)
            surfaces[f] = drafted_cylinder(
                s,
                out,
                p,
                neutral,
                angle
            );
        else
            throw std::runtime_error("A draft takes planes and cylinders along the pull");
    }

    return surfaces;
}

/// Return the leaning line of every edge that two drafted faces are tangent along.
std::map<int, Curve> tangent_curves(
    const BRep& solid,
    const std::map<int, Surface>& surfaces,
    const Vector& p,
    const Point& neutral,
    double angle
) {

    std::map<int, Curve> curves;

    for (int e = 0; e < solid.edge_count(); ++e) {
        if (solid.m_edges[e].curve_3d_index < 0)
            continue;

        const std::vector<BRepRef> beside = solid.edge_faces(e);

        if (beside.size() != 2 || beside[0].index == beside[1].index)
            continue;

        if (!surfaces.count(beside[0].index) || !surfaces.count(beside[1].index))
            continue;

        const brep_edge_frame::Spine spine = brep_edge_frame::spine(solid, e);
        const std::pair<double, double> domain = spine.curve.domain();
        const double middle = 0.5 * (domain.first + domain.second);
        const brep_edge_frame::Station st = brep_edge_frame::station(spine, middle);

        if (st.n[0].cross(st.n[1]).magnitude() > 1e-9)
            continue;

        const double rise = st.t.dot(p);
        brep_edge_frame::require(
            spine.curve.kind() == Curve::Kind::Line && std::abs(rise) > 1e-9,
            "Drafted faces tangent along an edge need it straight and not level"
        );
        const Point on = st.e + st.t * ((neutral - st.e).dot(p) / rise);
        const Vector level = (st.n[0] - p * st.n[0].dot(p)).normalized();
        const Vector d = p * std::cos(angle) - level * std::sin(angle);
        const double reach = 2.0 * (domain.second - domain.first) + 2.0 * on.distance(st.e);
        curves[e] = Curve::line(on - d * reach, on + d * reach);
    }

    return curves;
}

}

BRep draft(
    const BRep& solid,
    const std::vector<int>& faces,
    const Vector& pull,
    const Point& neutral,
    double angle,
    double tolerance
) {

    brep_edge_frame::require(
        pull.magnitude() > 0.0 && std::abs(angle) < 1.5,
        "A draft needs a pull direction and an angle under a quarter turn"
    );
    const Vector p = pull.normalized();
    const std::map<int, Surface> surfaces = drafted_surfaces(
        solid,
        faces,
        p,
        neutral,
        angle
    );
    const std::map<int, Curve> curves = tangent_curves(
        solid,
        surfaces,
        p,
        neutral,
        angle
    );

    try {
        return brep_tweak::replace(
            solid,
            surfaces,
            curves,
            tolerance
        );
    } catch (const std::runtime_error&) {
        BRep closed;
        ClosingDraft closing{
            .solid = solid,
            .surfaces = surfaces,
            .pull = p,
            .neutral = neutral,
            .tol = tolerance
        };

        if (angle > 0.0 && closing.build(closed))
            return closed;

        throw;
    }
}

}
