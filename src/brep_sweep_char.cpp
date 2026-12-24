#include "brep_sweep_char.h"
#include "bop.h"
#include "bop_builder_solid.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "closest.h"
#include "nurbs_hermite.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace laika_cpp::brep_sweep {
namespace char_detail {
namespace {

constexpr BRepOrientation F = BRepOrientation::Forward;
constexpr BRepOrientation R = BRepOrientation::Reversed;
constexpr double TURN = 2.0 * Tolerance::PI;
constexpr double STEP = 1e-6; // Step of differences in the scaled parameters.
constexpr double LEAST_LEAD = 1e-6; // Lead that counts as leading.

/// Throw the reason where a condition does not hold.
void require(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

/// Return 1 where a condition holds and -1 where not.
double sign_if(bool condition) {

    if (condition)
        return 1.0;

    return -1.0;
}

// ═══════════════════════════════════════════════════════════════════════════
// Plane geometry
// ═══════════════════════════════════════════════════════════════════════════

/// Point or vector in a plane.
struct Planar : std::array<double, 2> {};

/// Return the distance between two points.
double gap(const Planar& a, const Planar& b) {
    return std::hypot(a[0] - b[0], a[1] - b[1]);
}

/// Return a point moved along a direction.
Planar moved(const Planar& p, const Planar& direction, double by) {
    return {p[0] + by * direction[0], p[1] + by * direction[1]};
}

/// Return a direction turned back where it runs against another.
Planar along_with(const Planar& direction, const Planar& other) {

    if (direction[0] * other[0] + direction[1] * other[1] < 0.0)
        return {-direction[0], -direction[1]};

    return direction;
}

/// Return the signed area of a polygon.
double area(const std::vector<Planar>& loop) {

    double sum = 0.0;

    for (size_t i = 0; i < loop.size(); ++i) {
        const Planar& p = loop[i];
        const Planar& q = loop[(i + 1) % loop.size()];
        sum += 0.5 * (p[0] * q[1] - q[0] * p[1]);
    }

    return sum;
}

/// Return whether a point lies in a polygon.
bool within(const std::vector<Planar>& loop, const Planar& p) {

    bool in = false;
    size_t j = loop.size() - 1;

    for (size_t i = 0; i < loop.size(); ++i) {
        const Planar& a = loop[i];
        const Planar& b = loop[j];

        if ((a[1] > p[1]) != (b[1] > p[1]) &&
            p[0] < a[0] + (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]))
            in = !in;

        j = i;
    }

    return in;
}

/// Return the distance of a point from a segment.
double to_segment(const Planar& p, const Planar& a, const Planar& b) {

    const double dx = b[0] - a[0];
    const double dy = b[1] - a[1];
    const double squared = dx * dx + dy * dy;
    double t = 0.0;

    if (squared > 0.0)
        t = std::clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / squared, 0.0, 1.0);

    return gap(p, {a[0] + dx * t, a[1] + dy * t});
}

/// Return whether two segments cross, with the parts of their lengths where.
bool segments_cross(
    const Planar& a0,
    const Planar& a1,
    const Planar& b0,
    const Planar& b1,
    double& u,
    double& v
) {

    const double rx = a1[0] - a0[0];
    const double ry = a1[1] - a0[1];
    const double sx = b1[0] - b0[0];
    const double sy = b1[1] - b0[1];
    const double determinant = rx * sy - ry * sx;

    if (determinant == 0.0)
        return false;

    const double gx = b0[0] - a0[0];
    const double gy = b0[1] - a0[1];
    u = (gx * sy - gy * sx) / determinant;
    v = (gx * ry - gy * rx) / determinant;

    return !(u < -1e-9 || u > 1.0 + 1e-9 || v < -1e-9 || v > 1.0 + 1e-9);
}

// ═══════════════════════════════════════════════════════════════════════════
// Motion of a solid
// ═══════════════════════════════════════════════════════════════════════════

/// Box around points.
struct Extent {
    Point low = Point(1e300, 1e300, 1e300); // Lowest coordinates.
    Point high = Point(-1e300, -1e300, -1e300); // Highest coordinates.

    /// Extend the box to hold a point.
    void add(const Point& p) {
        for (int i = 0; i < 3; ++i) {
            low[i] = std::min(low[i], p[i]);
            high[i] = std::max(high[i], p[i]);
        }
    }

    /// Return the length of the diagonal.
    double size() const {
        return low.distance(high);
    }
};

/// What faces are split along: a contact with a velocity, or the zero of a level.
struct Field {
    const std::function<Vector(const Point&)>& velocity; // Velocity at a point.
    const std::function<double(const Point&)>* level =
        nullptr; // Level at a point, if faces are split by it.
    double fastest = 0.0; // Largest speed of the solid.
    double size = 0.0; // Diagonal of the solid.

    /// Set the speed and size of a solid given as meshes.
    void measure(const std::vector<Mesh>& meshes) {

        Extent extent;

        for (const Mesh& mesh : meshes)
            for (const Point& p : mesh.to_vertices_and_faces().first) {
                extent.add(p);

                if (level)
                    fastest = std::max(fastest, 1.0);
                else
                    fastest = std::max(fastest, velocity(p).magnitude());
            }

        size = extent.size();
    }
};

/// Return the first pcurve of an edge on a surface, null where it has none.
const BRepCurveOnSurface* pcurve_on(const BRepEdge& e, int surface) {

    for (const BRepCurveOnSurface& c : e.pcurves)
        if (c.surface_index == surface)
            return &c;

    return nullptr;
}

// ═══════════════════════════════════════════════════════════════════════════
// Contact of a face
// ═══════════════════════════════════════════════════════════════════════════

/// One use of an edge by a wire of the face.
struct EdgeUse {
    int edge = -1; // Edge index.
    bool forward = true; // Whether the wire runs it forward.
    const Curve2d* pcurve = nullptr; // Pcurve of the use.
    double p0 = 0.0; // Pcurve parameter where the edge starts.
    double p1 = 0.0; // Pcurve parameter where the edge ends.

    /// Return the part of the edge's length where the use starts or ends.
    double part(bool last) const {

        if (forward == last)
            return 1.0;

        return 0.0;
    }
};

/// Where the contact meets the boundary.
struct Root {
    int use = -1; // Use it lies on.
    double s = 0.0; // Part of the edge's length.
    Planar q{}; // Scaled parameters.
    int vertex = -1; // Vertex, -1 where none is there yet.
    bool taken = false; // Whether a branch ends there.
};

/// The contact across the face from one root to another, or closed.
struct Branch {
    std::vector<Planar> q; // Points along it.
    int from = -1; // Root where it starts, -1 where closed.
    int to = -1; // Root where it ends, -1 where closed.
    int edge = -1; // Edge made of it.
    std::vector<int> breaks; // Points on knot lines of the surface.
};

/// Crossing of a chord of a branch with a knot line.
struct Crossing {
    double part; // Part of the chord's length.
    Planar q; // Point of the contact on the line.
};

/// Return whether a crossing comes before another along a chord.
bool comes_before(const Crossing& a, const Crossing& b) {
    return a.part < b.part;
}

/// A branch with its points on knot lines marked.
struct MarkedLine {
    std::vector<Planar> q; // Points.
    std::vector<bool> marked; // Whether each lies on a knot line.

    /// Add a point.
    void add(const Planar& point, bool on_line) {

        q.push_back(point);
        marked.push_back(on_line);
    }

    /// Add the crossings up to a point; return whether the point moved onto the last.
    bool add_crossings(
        const std::vector<Crossing>& found,
        double reach,
        bool may_move,
        Planar& end
    ) {

        for (const Crossing& x : found) {
            if (gap(x.q, q.back()) < reach) {
                if (q.size() > 1 && !marked.back()) {
                    q.back() = x.q;
                    marked.back() = true;
                }
            } else if (gap(x.q, end) < reach) {
                if (may_move) {
                    end = x.q;

                    return true;
                }
            } else {
                add(x.q, true);
            }
        }

        return false;
    }
};

/// A face that leads in part, in its parameters scaled to the unit square of its outline.
struct Cut {
    const BRep& b; // Solid.
    const Surface& s; // Surface of the face.
    const Field& field; // What the face is split along.
    double out; // 1 where the surface normal points out of the solid, else -1.
    Planar lo{1e300, 1e300}; // Lowest parameters of the outline.
    Planar scale{1.0, 1.0}; // Extent of the parameters.
    std::vector<std::vector<EdgeUse>> wires; // Uses by wire.
    std::vector<EdgeUse> uses; // Uses of all wires.
    std::vector<std::vector<Planar>> outline; // Polygon of each wire.
    std::vector<Root> roots; // Where the contact meets the boundary.
    std::vector<Branch> branches; // The contact.
    std::array<std::vector<double>, 2> knots; // Scaled knots of the surface by direction.

    /// Prepare a face of a solid.
    Cut(const BRep& brep, int f, const Field& given)
        : b(brep),
        s(brep.m_surfaces[brep.m_faces[f].surface_index]),
        field(given),
        out(sign_if(brep.face_orientation(f) == F)) {

        read_wires(b.m_faces[f]);
        set_scale();

        for (const std::vector<EdgeUse>& wire : wires)
            add_outline(wire);

        const bool anticlockwise = !outline.empty() && area(outline[0]) > 0.0;
        require(anticlockwise, "The outline of a face that leads in part runs the wrong way round");
        set_knots();
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Outline
    // ═══════════════════════════════════════════════════════════════════════════

    /// Note the uses of every wire with their pcurves.
    void read_wires(const BRepFace& face) {
        for (const BRepRef& w : face.wires) {
            wires.emplace_back();

            for (const BRepRef& r : b.wire_edges(w)) {
                const BRepCurveOnSurface* on = pcurve_on(b.m_edges[r.index], face.surface_index);
                require(on != nullptr, "An edge of the solid has no pcurve on its face");
                const bool second = r.orientation == R && on->curve_2d_index_2 >= 0;
                const std::pair<double, double> range = b.pcurve_range(*on, second);
                int index = on->curve_2d_index;

                if (second)
                    index = on->curve_2d_index_2;

                EdgeUse use;
                use.edge = r.index;
                use.forward = r.orientation == F;
                use.pcurve = &b.m_curves_2d[index];
                use.p0 = range.first;
                use.p1 = range.second;
                wires.back().push_back(use);
            }
        }
    }

    /// Scale the parameters to the box of the outline.
    void set_scale() {

        Planar hi{-1e300, -1e300};

        for (const std::vector<EdgeUse>& wire : wires)
            for (const EdgeUse& use : wire)
                for (int k = 0; k <= 32; ++k) {
                    const Point uv = use.pcurve->point_at(use.p0 + (use.p1 - use.p0) * k / 32.0);

                    for (int d = 0; d < 2; ++d) {
                        lo[d] = std::min(lo[d], uv[d]);
                        hi[d] = std::max(hi[d], uv[d]);
                    }
                }

        for (int d = 0; d < 2; ++d)
            if (hi[d] - lo[d] > 1e-12)
                scale[d] = hi[d] - lo[d];
    }

    /// Add the polygon of a wire; throws where the wire does not close in the parameters.
    void add_outline(const std::vector<EdgeUse>& wire) {

        outline.emplace_back();

        for (const EdgeUse& use : wire) {
            uses.push_back(use);

            for (int k = 0; k < 64; ++k) {
                double part = 1.0 - k / 64.0;

                if (use.forward)
                    part = k / 64.0;

                outline.back().push_back(at(use, part));
            }
        }

        for (size_t i = 0; i < wire.size(); ++i) {
            const EdgeUse& next = wire[(i + 1) % wire.size()];
            const double apart = gap(at(wire[i], wire[i].part(true)), at(next, next.part(false)));
            require(
                apart < 1e-6,
                "A wire of a face that leads in part does not close in the surface's parameters"
            );
        }
    }

    /// Note a knot of the surface that lies inside the outline's box.
    void add_knot(int d, double k) {

        const double scaled = (k - lo[d]) / scale[d];
        const bool inside_box = scaled > 1e-9 && scaled < 1.0 - 1e-9;

        if (inside_box && (knots[d].empty() || scaled > knots[d].back() + 1e-12))
            knots[d].push_back(scaled);
    }

    /// Note the knots of the surface or of the curve it is swept from.
    void set_knots() {

        if (s.kind() == Surface::Kind::Nurbs) {
            const NurbsSurface n = s.nurbs();

            for (int d = 0; d < 2; ++d)
                for (int k = 0; k < n.nurbsknot_count(d); ++k)
                    add_knot(d, n.nurbsknot(d, k));

            return;
        }

        const bool extrusion = s.kind() == Surface::Kind::Extrusion;

        if (!extrusion && s.kind() != Surface::Kind::Revolution)
            return;

        if (s.profile().kind() != Curve::Kind::Nurbs)
            return;

        const NurbsCurve n = s.profile().nurbs();

        for (int k = 0; k < n.nurbsknot_count(); ++k)
            add_knot(int(!extrusion), n.nurbsknot(k));
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Points and derivatives
    // ═══════════════════════════════════════════════════════════════════════════

    /// Return the scaled parameters at a part of a use's length.
    Planar at(const EdgeUse& use, double part) const {

        const Point p = use.pcurve->point_at(use.p0 + (use.p1 - use.p0) * part);

        return {(p[0] - lo[0]) / scale[0], (p[1] - lo[1]) / scale[1]};
    }

    /// Return the point of the surface at scaled parameters.
    Point point(const Planar& q) const {
        return s.point_at(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1]);
    }

    /// Return the parameters of the surface at scaled parameters.
    Point uv(const Planar& q) const {
        return Point(lo[0] + q[0] * scale[0], lo[1] + q[1] * scale[1], 0.0);
    }

    /// Return whether scaled parameters lie in the face.
    bool inside(const Planar& q) const {

        bool in = false;

        for (const std::vector<Planar>& loop : outline)
            in = in != within(loop, q);

        return in;
    }

    /// Return the level, or the outward normal's part along the velocity over the largest speed.
    double g(const Planar& q) const {

        const double u = lo[0] + q[0] * scale[0];
        const double v = lo[1] + q[1] * scale[1];

        if (field.level)
            return (*field.level)(s.point_at(u, v));

        Vector n = s.normal_at(u, v);

        if (!(n.magnitude() > 0.5)) {
            const double aside = 1e-7 * sign_if(q[1] < 0.5);
            n = s.normal_at(u, lo[1] + (q[1] + aside) * scale[1]);
        }

        return out * n.dot(field.velocity(s.point_at(u, v))) / field.fastest;
    }

    /// Return the step of a one-sided difference beside a knot line or the box, else 0.
    double one_sided_step(const Planar& q, int i) const {

        for (double k : knots[i])
            if (std::abs(q[i] - k) < STEP) {
                if (q[i] < k)
                    return -STEP;

                return STEP;
            }

        if (!(q[i] < STEP || q[i] > 1.0 - STEP))
            return 0.0;

        if (q[i] < 0.5)
            return STEP;

        return -STEP;
    }

    /// Return the gradient of g by differences.
    Planar gradient(const Planar& q) const {

        Planar grad{};

        for (int i = 0; i < 2; ++i) {
            Planar a = q;
            Planar c = q;
            const double side = one_sided_step(q, i);

            if (side != 0.0) {
                a[i] += side;
                c[i] += 2.0 * side;
                grad[i] = (-3.0 * g(q) + 4.0 * g(a) - g(c)) / (2.0 * side);
            } else {
                a[i] -= STEP;
                c[i] += STEP;
                grad[i] = (g(c) - g(a)) / (2.0 * STEP);
            }
        }

        return grad;
    }

    /// Move a point onto the contact; return whether it got there.
    bool settle(Planar& q) const {

        for (int i = 0; i < 30; ++i) {
            const double value = g(q);

            if (std::abs(value) < 1e-14)
                return true;

            const Planar grad = gradient(q);
            const double norm = grad[0] * grad[0] + grad[1] * grad[1];

            if (!(norm > 1e-20))
                return false;

            q[0] -= value * grad[0] / norm;
            q[1] -= value * grad[1] / norm;
        }

        return std::abs(g(q)) < 1e-11;
    }

    /// Find the unit direction of the contact at a point of it; return whether there is one.
    bool heading(const Planar& q, Planar& tau) const {

        const Planar grad = gradient(q);
        const double norm = std::hypot(grad[0], grad[1]);

        if (!(norm > 1e-9))
            return false;

        tau = {grad[1] / norm, -grad[0] / norm};

        return true;
    }

    /// Return the derivative of the surface point along a direction.
    Vector speed(const Planar& q, const Planar& tau) const {
        return (point(moved(q, tau, STEP)) - point(moved(q, tau, -STEP))) * (0.5 / STEP);
    }

    /// Return the cosine of the velocity to the side that leads, across the contact.
    double crossing(const Planar& q) const {

        const Vector su = (point({q[0] + STEP, q[1]}) - point({q[0] - STEP, q[1]})) * (0.5 / STEP);
        const Vector sv = (point({q[0], q[1] + STEP}) - point({q[0], q[1] - STEP})) * (0.5 / STEP);
        const Vector v = field.velocity(point(q));
        const double uu = su.dot(su);
        const double uv = su.dot(sv);
        const double vv = sv.dot(sv);
        const double det = uu * vv - uv * uv;

        if (!(det > 1e-9 * uu * vv))
            return 0.0;

        const double a = (su.dot(v) * vv - sv.dot(v) * uv) / det;
        const double c = (uu * sv.dot(v) - uv * su.dot(v)) / det;
        const Planar grad = gradient(q);
        const double norm = std::hypot(grad[0], grad[1]) * std::hypot(a, c);

        if (norm > 0.0)
            return (grad[0] * a + grad[1] * c) / norm;

        return 0.0;
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Knot lines on the contact
    // ═══════════════════════════════════════════════════════════════════════════

    /// Return where a chord of the contact crosses knot lines, in order along it.
    std::vector<Crossing> knot_crossings(const Planar& a, const Planar& c, double reach) const {

        std::vector<Crossing> found;

        for (int d = 0; d < 2; ++d)
            for (double k : knots[d]) {
                if ((a[d] - k) * (c[d] - k) >= 0.0)
                    continue;

                const double part = (k - a[d]) / (c[d] - a[d]);
                Planar x{a[0] + (c[0] - a[0]) * part, a[1] + (c[1] - a[1]) * part};
                x[d] = k;

                for (int it = 0; it < 30 && std::abs(g(x)) >= 1e-14; ++it) {
                    const double slope = gradient(x)[1 - d];

                    if (!(std::abs(slope) > 1e-9))
                        break;

                    x[1 - d] -= g(x) / slope;
                }

                if (std::abs(g(x)) < 1e-11 && to_segment(x, a, c) < 2.0 * reach)
                    found.push_back({part, x});
            }

        std::sort(found.begin(), found.end(), comes_before);

        return found;
    }

    /// Mark where a branch crosses knot lines of its surface.
    void mark_breaks(Branch& branch) const {

        MarkedLine line;
        line.add(branch.q.front(), false);

        for (size_t i = 0; i + 1 < branch.q.size(); ++i) {
            const Planar a = line.q.back();
            Planar c = branch.q[i + 1];
            const double reach = 0.25 * gap(a, c);
            const bool may_move = i + 2 < branch.q.size();
            const bool on_line = line.add_crossings(
                knot_crossings(a, c, reach),
                reach,
                may_move,
                c
            );
            line.add(c, on_line);
        }

        branch.q = std::move(line.q);

        for (size_t i = 1; i + 1 < branch.q.size(); ++i)
            if (line.marked[i])
                branch.breaks.push_back(int(i));
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Roots on the boundary
    // ═══════════════════════════════════════════════════════════════════════════

    /// Add a root unless one is there.
    void add_root(int use, double part, int vertex) {

        const Planar q = at(uses[use], part);

        for (const Root& r : roots)
            if (gap(r.q, q) < 1e-8)
                return;

        roots.push_back({use, part, q, vertex, false});
    }

    /// Return the part of a use between a and c where g changes sign.
    double sign_change(
        const EdgeUse& use,
        double a,
        double c,
        double value_at_a
    ) const {

        for (int it = 0; it < 80 && c - a > 1e-15; ++it) {
            const double m = 0.5 * (a + c);
            const double value = g(at(use, m));

            if ((value > 0.0) == (value_at_a > 0.0) && value != 0.0) {
                a = m;
                value_at_a = value;
            } else {
                c = m;
            }
        }

        return 0.5 * (a + c);
    }

    /// Add the root at a sign change of a use, at a vertex where it is near one.
    void add_sign_change(int i, double part) {

        const EdgeUse& use = uses[i];
        const BRepEdge& e = b.m_edges[use.edge];
        const double snap = std::max(10.0 * e.tolerance, 1e-7 * field.size);
        const Point p = point(at(use, part));

        if (!e.degenerated && p.distance(point(at(use, 0.0))) < snap)
            add_root(i, 0.0, e.start_vertex);
        else if (!e.degenerated && p.distance(point(at(use, 1.0))) < snap)
            add_root(i, 1.0, e.end_vertex);
        else
            add_root(i, part, -1);
    }

    /// Find where g vanishes on every use.
    void find_roots() {

        constexpr int K = 49;
        constexpr double zero = 1e-9;

        for (int i = 0; i < int(uses.size()); ++i) {
            const EdgeUse& use = uses[i];
            const BRepEdge& e = b.m_edges[use.edge];

            if (std::abs(g(at(use, 0.0))) < zero)
                add_root(i, 0.0, e.start_vertex);

            if (std::abs(g(at(use, 1.0))) < zero)
                add_root(i, 1.0, e.end_vertex);

            int last = -1;
            double last_value = 0.0;

            for (int k = 0; k <= K; ++k) {
                const double value = g(at(use, double(k) / K));

                if (std::abs(value) < zero && (k == 0 || k == K))
                    continue;

                if (last >= 0 && (value > 0.0) != (last_value > 0.0))
                    add_sign_change(
                        i,
                        sign_change(
                            use,
                            double(last) / K,
                            double(k) / K,
                            last_value
                        )
                    );

                last = k;
                last_value = value;
            }
        }
    }

    // ═══════════════════════════════════════════════════════════════════════════
    // Branches across the face
    // ═══════════════════════════════════════════════════════════════════════════

    /// Step along the contact by the midpoint rule; return whether that stays on it.
    bool step_along(
        const Planar& q,
        Planar& tau,
        double& h,
        Planar& next
    ) const {

        Planar now{};

        if (!heading(q, now))
            return false;

        tau = along_with(now, tau);
        h = std::min(1.0 / 300.0, field.size / 600.0 / std::max(speed(q, tau).magnitude(), 1e-12));
        Planar half{};

        if (!heading(moved(q, tau, 0.5 * h), half))
            return false;

        next = moved(q, along_with(half, tau), h);

        return settle(next);
    }

    /// Return the free root nearest a step and lower the distance to its own; -1 for none.
    int root_near(
        const Planar& q,
        const Planar& next,
        int from,
        double& distance
    ) const {

        int hit = -1;

        for (int r = 0; r < int(roots.size()); ++r) {
            if (r == from || roots[r].taken)
                continue;

            const double d = to_segment(roots[r].q, q, next);

            if (d < distance) {
                hit = r;
                distance = d;
            }
        }

        return hit;
    }

    /// March the contact one way until it meets a root or comes back; return whether it does.
    bool march(
        const Planar& start,
        Planar tau,
        int from,
        Branch& branch
    ) const {

        std::vector<Planar> points{start};
        Planar q = start;

        for (int step = 0; step < 200000; ++step) {
            Planar next{};
            double h = 0.0;

            if (!step_along(
                q,
                tau,
                h,
                next
            ))
                return false;

            double distance = 0.25 * gap(q, next) + 1e-9;
            const int hit = root_near(
                q,
                next,
                from,
                distance
            );

            if (hit >= 0) {
                if (gap(points.back(), roots[hit].q) < 0.3 * h && points.size() > 1)
                    points.pop_back();

                points.push_back(roots[hit].q);
                branch = {points, from, hit, -1, {}};

                return true;
            }

            if (from < 0 && step > 2 && to_segment(start, q, next) < distance) {
                if (gap(points.back(), start) < 0.3 * h)
                    points.pop_back();

                points.push_back(start);
                branch = {points, -1, -1, -1, {}};

                return true;
            }

            if (!inside(next))
                return false;

            points.push_back(next);
            q = next;
        }

        return false;
    }

    /// Return whether a point lies within a distance of a branch.
    bool on_branch(const Planar& q, double reach) const {

        for (const Branch& branch : branches)
            for (size_t i = 0; i + 1 < branch.q.size(); ++i)
                if (to_segment(q, branch.q[i], branch.q[i + 1]) < reach)
                    return true;

        return false;
    }

    /// Follow the contact from a root into the face either way; return whether it enters.
    bool enter(int r, const Planar& tau) {

        for (double way : {1.0, -1.0}) {
            const Planar direction{way * tau[0], way * tau[1]};

            if (!inside(moved(roots[r].q, direction, 1e-3)) &&
                !inside(moved(roots[r].q, direction, 1e-4)))
                continue;

            Branch branch;

            if (march(
                roots[r].q,
                direction,
                r,
                branch
            )) {
                roots[r].taken = true;
                roots[branch.to].taken = true;
                branches.push_back(std::move(branch));

                return true;
            }

            require(
                roots[r].vertex >= 0,
                "The contact of a face with its motion could not be followed across the face"
            );
        }

        return false;
    }

    /// Follow the contact from every root that no branch has taken.
    void trace_from_roots() {
        for (int r = 0; r < int(roots.size()); ++r) {
            if (roots[r].taken)
                continue;

            const bool at_vertex = roots[r].vertex >= 0;
            Planar tau{};

            if (!heading(roots[r].q, tau)) {
                const char* why = "The contact of a face with its motion has no direction "
                    "where it meets the face's boundary";
                require(at_vertex, why);
                continue;
            }

            const bool entered = enter(r, tau);
            require(
                entered || at_vertex,
                "The contact of a face with its motion does not enter the face from its boundary"
            );
        }
    }

    /// Follow a closed contact through a grid segment where g changes sign away from every branch.
    void trace_through(Planar a, Planar c, double reach) {

        if (!inside(a) || !inside(c))
            return;

        double value = g(a);

        if ((value > 0.0) == (g(c) > 0.0) || on_branch(a, reach) || on_branch(c, reach))
            return;

        for (int it = 0; it < 60; ++it) {
            const Planar m{0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1])};
            const double middle = g(m);

            if ((middle > 0.0) == (value > 0.0)) {
                a = m;
                value = middle;
            } else {
                c = m;
            }
        }

        Planar tau{};
        Branch branch;
        const bool closed = settle(a) && heading(a, tau) &&
            march(
                a,
                tau,
                -1,
                branch
            ) &&
            branch.to < 0;
        require(closed, "A contact inside a face could not be followed back to its start");
        branches.push_back(std::move(branch));
    }

    /// Find the whole contact on the face.
    void trace() {

        constexpr int N = 48;
        find_roots();
        trace_from_roots();

        for (int d = 0; d < 2; ++d)
            for (int i = 1; i < N; ++i)
                for (int j = 0; j < N; ++j) {
                    Planar a{};
                    Planar c{};
                    a[d] = double(i) / N;
                    c[d] = a[d];
                    a[1 - d] = double(j) / N;
                    c[1 - d] = double(j + 1) / N;
                    trace_through(a, c, 2.0 / N);
                }

        for (Branch& branch : branches)
            mark_breaks(branch);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Curve through a branch
// ═══════════════════════════════════════════════════════════════════════════

/// Tangent of the contact and of its pcurve per unit of length.
struct Rates {
    Vector tangent; // Unit tangent.
    Vector rate; // Derivative of the parameters.
};

/// A branch as a curve with its pcurve.
struct Fitted {
    Curve world; // Curve.
    Curve2d pcurve; // Its pcurve.
    double deviation = 1e300; // Largest distance of the curve from the surface under its pcurve.
};

/// Fits a branch by its points, tangents and curvatures.
struct BranchFit {
    const Cut& cut; // Face of the branch.
    const Branch& branch; // Branch.
    double target; // Distance the curve may lie off the surface.
    int n; // Last point.
    std::vector<double> t; // Length up to each point.
    std::vector<Point> p; // Points.
    std::vector<Point> w; // Parameters of the points.
    std::vector<Rates> first; // First derivatives.
    std::vector<std::array<Rates, 2>> second; // Second derivatives before and after each point.
    std::vector<bool> stop; // Whether spans end at each point.
    std::vector<bool> known; // Whether each point's second derivatives are set.

    /// Prepare the points of a branch.
    BranchFit(const Cut& face, const Branch& given, double distance)
        : cut(face),
        branch(given),
        target(distance),
        n(int(given.q.size()) - 1),
        second(given.q.size()),
        stop(given.q.size(), false),
        known(given.q.size(), false) {

        for (int i = 0; i <= n; ++i) {
            p.push_back(cut.point(branch.q[i]));
            w.push_back(cut.uv(branch.q[i]));
            first.push_back(rates_at(branch.q[i], toward(i)));

            if (i == 0) {
                t.push_back(0.0);
                continue;
            }

            const Vector turn = first[i].tangent - first[i - 1].tangent;
            t.push_back(t[i - 1] + p[i].distance(p[i - 1]) * (1.0 + turn.dot(turn) / 24.0));
        }

        stop[0] = true;
        stop[n] = true;

        for (int i : branch.breaks)
            stop[i] = true;
    }

    /// Return the chord from a point to the next, or to the last from the one before.
    Planar toward(int i) const {

        const int start = std::min(i, n - 1);
        const Planar& a = branch.q[start];
        const Planar& c = branch.q[start + 1];

        return {c[0] - a[0], c[1] - a[1]};
    }

    /// Return the unit direction of the contact at a point, the way given.
    Planar heading_with(const Planar& q, const Planar& way) const {

        Planar tau{};
        require(cut.heading(q, tau), "The contact of a face with its motion has no direction");

        return along_with(tau, way);
    }

    /// Return the first derivatives by length at a point of the contact, run the way given.
    Rates rates_at(const Planar& q, const Planar& way) const {

        const Planar tau = heading_with(q, way);
        const Vector v = cut.speed(q, tau);
        const double length = v.magnitude();
        require(
            length > 1e-12,
            "The contact of a face with its motion stands still on the surface"
        );
        Rates rates;
        rates.tangent = v * (1.0 / length);
        rates.rate = Vector(tau[0] * cut.scale[0] / length, tau[1] * cut.scale[1] / length, 0.0);

        return rates;
    }

    /// Return the distance of the curve from the surface under its pcurve at a length.
    double off_surface(const Fitted& made, double at) const {

        const Point on = made.pcurve.point_at(at);

        return cut.s.point_at(on[0], on[1]).distance(made.world.point_at(at));
    }

    /// Return whether the branch is a line that also runs straight in the parameters.
    bool straight() const {

        if (!(p[0].distance(p[n]) > 1e-9 * cut.field.size))
            return false;

        const double chord = w[0].distance(w[n]);

        for (int i = 0; i <= n; ++i) {
            if (!((first[i].tangent - first[0].tangent).magnitude() < 1e-9))
                return false;

            if (!(std::abs((w[i] - w[0]).cross(w[n] - w[0])[2]) < 1e-9 * chord * chord))
                return false;
        }

        return true;
    }

    /// Try a line; return whether it lies on the surface at its pcurve.
    bool fit_line(Fitted& made) const {

        if (!straight())
            return false;

        made.world = Curve::line(
            p[0],
            first[0].tangent,
            0.0,
            t[n]
        );
        const Vector rate = (w[n] - w[0]) * (1.0 / t[n]);
        made.pcurve = Curve2d(
            Curve::line(
                w[0],
                rate,
                0.0,
                t[n]
            )
        );

        if (!(std::abs(rate.magnitude() - 1.0) < 1e-12))
            return false;

        made.deviation = 0.0;

        for (int k = 0; k < 32; ++k)
            made.deviation = std::max(made.deviation, off_surface(made, t[n] * (k + 0.5) / 32));

        return made.deviation <= target;
    }

    /// Return the derivatives a short way along the contact and the distance there.
    Rates beside(
        int i,
        const Planar& tau,
        double reach,
        double& distance
    ) const {

        Planar at = moved(branch.q[i], tau, reach);
        require(cut.settle(at), "The contact of a face with its motion could not be followed");
        const Rates rates = rates_at(at, toward(i));
        distance = cut.point(at).distance(p[i]);

        return rates;
    }

    /// Set the second derivatives at a point where the curve goes on smoothly.
    void set_smooth(int i, const Planar& tau, double reach) {

        double before = 0.0;
        double after = 0.0;
        const Rates a = beside(
            i,
            tau,
            -reach,
            before
        );
        const Rates c = beside(
            i,
            tau,
            reach,
            after
        );
        const double scale = 1.0 / (before + after);
        second[i][0].tangent = (c.tangent - a.tangent) * scale;
        second[i][0].rate = (c.rate - a.rate) * scale;
        second[i][1] = second[i][0];
    }

    /// Set the second derivatives at a point from one side.
    void set_one_sided(
        int i,
        const Planar& tau,
        double reach,
        int side
    ) {

        double near = 0.0;
        double far = 0.0;
        const Rates a = beside(
            i,
            tau,
            reach,
            near
        );
        const Rates c = beside(
            i,
            tau,
            2.0 * reach,
            far
        );
        const double scale = sign_if(side == 1) / (2.0 * near);
        second[i][side].tangent = (first[i].tangent * -3.0 + a.tangent * 4.0 - c.tangent) * scale;
        second[i][side].rate = (first[i].rate * -3.0 + a.rate * 4.0 - c.rate) * scale;
    }

    /// Set the second derivatives at a point, once.
    void set_second(int i) {

        if (known[i])
            return;

        known[i] = true;
        const Planar tau = heading_with(branch.q[i], toward(i));
        double before = 0.0;
        double after = 0.0;

        if (i < n)
            after = 0.2 * gap(branch.q[i], branch.q[i + 1]);

        if (i > 0)
            before = 0.2 * gap(branch.q[i], branch.q[i - 1]);

        if (!stop[i]) {
            set_smooth(i, tau, std::min(after, before));

            return;
        }

        if (before != 0.0)
            set_one_sided(
                i,
                tau,
                -before,
                0
            );

        if (after != 0.0)
            set_one_sided(
                i,
                tau,
                after,
                1
            );
    }

    /// Return the points spans are first drawn between: the stops and evenly among them.
    std::vector<int> first_nodes() const {

        std::vector<int> nodes{0};
        int last = 0;

        for (int i = 1; i <= n; ++i) {
            if (!stop[i])
                continue;

            const int pieces = std::clamp(
                int(std::ceil(4.0 * (i - last) / n)),
                1,
                std::max(1, i - last)
            );

            for (int j = 1; j <= pieces; ++j)
                nodes.push_back(last + int(std::llround(double(j) * (i - last) / pieces)));

            last = i;
        }

        return nodes;
    }

    /// Fit quintics through points of the branch.
    void fit_nodes(const std::vector<int>& nodes, Fitted& made) {

        std::vector<nurbs_hermite::QuinticSpan> world;
        std::vector<nurbs_hermite::QuinticSpan> flat;

        for (size_t k = 0; k + 1 < nodes.size(); ++k) {
            const int a = nodes[k];
            const int c = nodes[k + 1];
            set_second(a);
            set_second(c);
            const Rates& from = first[a];
            const Rates& to = first[c];
            const Rates& start = second[a][1];
            const Rates& end = second[c][0];
            nurbs_hermite::QuinticSpan
                span{t[a], t[c], p[a], p[c], from.tangent, to.tangent, {}, {}};
            span.start_second = start.tangent;
            span.end_second = end.tangent;
            world.push_back(span);
            flat.push_back({t[a], t[c], w[a], w[c], from.rate, to.rate, start.rate, end.rate});
        }

        const NurbsCurve curve = nurbs_hermite::quintic(world);
        const NurbsCurve pcurve = nurbs_hermite::quintic(flat);
        require(
            curve.is_valid() && pcurve.is_valid(),
            "The contact of a face with its motion could not be fitted"
        );
        made.world = Curve(curve);
        made.pcurve = Curve2d(pcurve);
    }

    /// Measure the fit; return the points with every span too far off the surface halved.
    std::vector<int> refined(const std::vector<int>& nodes, Fitted& made) const {

        made.deviation = 0.0;
        std::vector<int> finer{nodes[0]};

        for (size_t k = 0; k + 1 < nodes.size(); ++k) {
            const double start = t[nodes[k]];
            double off = 0.0;

            for (double part : {0.1, 0.3, 0.5, 0.7, 0.9})
                off = std::max(off, off_surface(made, start + (t[nodes[k + 1]] - start) * part));

            made.deviation = std::max(made.deviation, off);

            if (off > target && nodes[k + 1] - nodes[k] > 1)
                finer.push_back((nodes[k] + nodes[k + 1]) / 2);

            finer.push_back(nodes[k + 1]);
        }

        return finer;
    }

    /// Return the branch as a line or as quintics no farther off the surface than the target.
    Fitted fit() {

        Fitted made;

        if (fit_line(made))
            return made;

        std::vector<int> nodes = first_nodes();

        for (int round = 0; round < 16; ++round) {
            fit_nodes(nodes, made);
            std::vector<int> finer = refined(nodes, made);

            if (made.deviation <= target || finer.size() == nodes.size())
                break;

            nodes = std::move(finer);
        }

        return made;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Faces that lead
// ═══════════════════════════════════════════════════════════════════════════

/// Least and most of a value over a face.
struct Range {
    double least = 0.0; // Least value.
    double most = 0.0; // Most value.

    /// Extend the range by a value.
    void add(double value) {

        least = std::min(least, value);
        most = std::max(most, value);
    }
};

/// Return the middle of a polygon of a mesh.
Point middle_of(const std::vector<Point>& points, const std::vector<size_t>& polygon) {

    Point p(0, 0, 0);

    for (size_t i : polygon)
        p = p + (points[i] - Point(0, 0, 0)) * (1.0 / polygon.size());

    return p;
}

/// Return the greatest distance from the middle to a corner of a polygon.
double polygon_span(
    const std::vector<Point>& points,
    const std::vector<size_t>& polygon,
    const Point& middle
) {

    double span = 0.0;

    for (size_t i : polygon)
        span = std::max(span, points[i].distance(middle));

    return span;
}

/// Step a local 2D Newton foot search on a NURBS surface.
bool step_warm_nurbs_foot(
    const NurbsSurface& ns,
    const Point& query,
    double& u,
    double& v
) {

    const std::pair<double, double> u_dom = ns.domain(0);
    const std::pair<double, double> v_dom = ns.domain(1);
    u = std::clamp(u, u_dom.first, u_dom.second);
    v = std::clamp(v, v_dom.first, v_dom.second);
    const xyz q{query[0], query[1], query[2]};
    std::array<xyz, 6> d{};

    for (int k = 0; k < 8; ++k) {
        if (!ns.jet(
            u,
            v,
            2,
            d
        ))
            return false;

        const xyz r = q - d[0];
        const double gu = d[3].dot(r);
        const double gv = d[1].dot(r);

        if (std::abs(gu) < 1e-13 && std::abs(gv) < 1e-13)
            break;

        double huu = d[3].dot(d[3]) - r.dot(d[5]);
        double huv = d[3].dot(d[1]) - r.dot(d[4]);
        double hvv = d[1].dot(d[1]) - r.dot(d[2]);
        double det = huu * hvv - huv * huv;

        if (det <= 1e-20) {
            huu = d[3].dot(d[3]);
            huv = d[3].dot(d[1]);
            hvv = d[1].dot(d[1]);
            det = huu * hvv - huv * huv;

            if (det <= 1e-30)
                return false;
        }

        u = std::clamp(u + (hvv * gu - huv * gv) / det, u_dom.first, u_dom.second);
        v = std::clamp(v + (huu * gv - huv * gu) / det, v_dom.first, v_dom.second);
    }

    return true;
}

/// Return whether (u, v) lies strictly inside the parameter domain of ns.
bool warm_foot_interior(const NurbsSurface& ns, double u, double v) {

    const std::pair<double, double> u_dom = ns.domain(0);
    const std::pair<double, double> v_dom = ns.domain(1);
    const double eps_u = 1e-11 * (u_dom.second - u_dom.first);
    const double eps_v = 1e-11 * (v_dom.second - v_dom.first);

    return u > u_dom.first + eps_u && u < u_dom.second - eps_u &&
        v > v_dom.first + eps_v && v < v_dom.second - eps_v;
}

/// Refine a warm-started foot on a NURBS surface, false where it leaves the local basin.
bool try_warm_nurbs_foot(
    const NurbsSurface& ns,
    const Point& query,
    double max_dist,
    std::pair<double, double>& uv,
    Point& on_out,
    Vector& normal_out
) {

    double u = uv.first;
    double v = uv.second;

    if (!step_warm_nurbs_foot(
        ns,
        query,
        u,
        v
    ) || !warm_foot_interior(ns, u, v))
        return false;

    std::array<xyz, 6> d{};

    if (!ns.jet(
        u,
        v,
        1,
        d
    ))
        return false;

    on_out = Point(d[0][0], d[0][1], d[0][2]);

    if (on_out.distance(query) > max_dist)
        return false;

    const xyz r = xyz{query[0], query[1], query[2]} - d[0];
    const double ortho_u = 1e-10 * (1.0 + d[2].length());
    const double ortho_v = 1e-10 * (1.0 + d[1].length());

    if (std::abs(d[2].dot(r)) > ortho_u || std::abs(d[1].dot(r)) > ortho_v)
        return false;

    const xyz cr = d[2].cross(d[1]);
    const double len = cr.length();

    if (!(len > 1e-12))
        return false;

    uv = {u, v};
    normal_out = Vector(cr[0] / len, cr[1] / len, cr[2] / len);

    return true;
}

/// Return the range of the level, or of the normal's cosine to the velocity, over a face's mesh.
Range lead_of(
    const BRep& b,
    int f,
    const Mesh& mesh,
    const Field& field
) {

    const Surface& s = b.m_surfaces[b.m_faces[f].surface_index];
    const bool is_nurbs = s.kind() == Surface::Kind::Nurbs;
    const double out = sign_if(b.face_orientation(f) == F);
    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> data =
        mesh.to_vertices_and_faces();
    Range range{1.0, -1.0};
    std::pair<double, double> uv{0.0, 0.0};
    bool has_uv = false;

    for (const std::vector<size_t>& polygon : data.second) {
        const Point mid = middle_of(data.first, polygon);
        Point on;
        Vector normal;
        bool warm_ok = false;

        if (is_nurbs && has_uv) {
            const double max_d = 2.0 * polygon_span(data.first, polygon, mid) + 1e-6;
            warm_ok = try_warm_nurbs_foot(
                s.nurbs(),
                mid,
                max_d,
                uv,
                on,
                normal
            );
        }

        if (!warm_ok) {
            uv = s.closest_parameters(mid);
            on = s.point_at(uv.first, uv.second);
            has_uv = true;

            if (!field.level)
                normal = s.normal_at(uv.first, uv.second);
        }

        if (field.level) {
            range.add((*field.level)(on));
            continue;
        }

        const Vector v = field.velocity(on);

        if (!(v.magnitude() < 1e-12))
            range.add(normal.dot(v) * out / v.magnitude());
    }

    if (field.level)
        for (const Point& p : data.first)
            range.add((*field.level)(p));

    return range;
}

// ═══════════════════════════════════════════════════════════════════════════
// Surfaces of their own
// ═══════════════════════════════════════════════════════════════════════════

/// Uses of an edge by one face.
struct EdgeCount {
    int uses = 0; // Number of uses.
    bool reversed = false; // Whether the first runs it backward.
};

/// Give an edge its own pcurve on a copy of a surface.
void copy_pcurve(
    BRepEdge& e,
    const EdgeCount& count,
    int from,
    int to
) {

    const BRepCurveOnSurface* on = pcurve_on(e, from);
    require(on != nullptr, "An edge of the solid has no pcurve on its face");
    BRepCurveOnSurface own = *on;
    own.surface_index = to;

    if (count.uses == 1 && count.reversed && own.curve_2d_index_2 >= 0) {
        own.curve_2d_index = own.curve_2d_index_2;
        own.range = own.range_2;
    }

    if (count.uses == 1) {
        own.curve_2d_index_2 = -1;
        own.range_2 = {0.0, 0.0};
    }

    e.pcurves.push_back(own);
}

/// Return a solid with a surface of its own for every face.
BRep with_own_surfaces(const BRep& given) {

    BRep solid = given;
    std::vector<int> owners(solid.m_surfaces.size(), 0);

    for (BRepFace& f : solid.m_faces) {
        if (++owners[f.surface_index] == 1)
            continue;

        const int from = f.surface_index;
        f.surface_index = solid.add_surface(given.m_surfaces[from]);
        std::map<int, EdgeCount> counts;

        for (const BRepRef& w : f.wires)
            for (const BRepRef& r : solid.wire_edges(w)) {
                EdgeCount& count = counts[r.index];

                if (count.uses == 0)
                    count.reversed = r.orientation == R;

                ++count.uses;
            }

        for (const BRepRef& w : f.wires)
            for (const BRepRef& r : solid.wire_edges(w))
                if (!pcurve_on(solid.m_edges[r.index], f.surface_index))
                    copy_pcurve(
                        solid.m_edges[r.index],
                        counts[r.index],
                        from,
                        f.surface_index
                    );
    }

    return solid;
}

// ═══════════════════════════════════════════════════════════════════════════
// Pieces of a face
// ═══════════════════════════════════════════════════════════════════════════

/// One direction of an edge piece on the face that is split.
struct Half {
    int edge = -1; // Edge of the result.
    BRepOrientation orientation = F; // Direction it runs the edge.
    std::vector<Planar> q = {}; // Points along it.
    int start = -1; // Node where it starts.
    int end = -1; // Node where it ends.
    double leave = 0.0; // Angle at which it leaves its start.
    double back = 0.0; // Angle from its end back along it.
};

/// The halves of a split face joined into loops, and the pieces they bound.
struct Pieces {
    std::vector<Half> halves = {}; // Edge pieces and branches.
    std::vector<Planar> nodes = {}; // Points where halves meet.
    std::vector<std::vector<int>> loops = {}; // Halves of each loop.
    std::vector<std::vector<Planar>> polygons = {}; // Polygon of each loop.
    std::vector<double> areas = {}; // Its signed area.
    std::vector<int> outer = {}; // Loop around each hole, else -1.

    /// Return the node at a point, a new one where there is none.
    int node_at(const Planar& q) {

        for (size_t i = 0; i < nodes.size(); ++i)
            if (gap(nodes[i], q) < 1e-7)
                return int(i);

        nodes.push_back(q);

        return int(nodes.size()) - 1;
    }

    /// Add a half with its nodes and angles.
    void add(Half h) {

        const size_t m = h.q.size() - 1;
        h.start = node_at(h.q.front());
        h.end = node_at(h.q.back());
        h.leave = std::atan2(h.q[1][1] - h.q[0][1], h.q[1][0] - h.q[0][0]);
        h.back = std::atan2(h.q[m - 1][1] - h.q[m][1], h.q[m - 1][0] - h.q[m][0]);
        halves.push_back(std::move(h));
    }

    /// Return the half that follows another: the first clockwise from the way back.
    int next_half(size_t current) const {

        int next = -1;
        double best = 1e300;

        for (size_t h = 0; h < halves.size(); ++h) {
            if (halves[h].start != halves[current].end)
                continue;

            double turn = std::fmod(halves[current].back - halves[h].leave + 2.0 * TURN, TURN);

            if (turn < 1e-9)
                turn += TURN;

            if (turn < best) {
                best = turn;
                next = int(h);
            }
        }

        require(next >= 0, "A piece of a face split along its contact leads nowhere");

        return next;
    }

    /// Join the halves into loops with the face on their left.
    void join_loops() {

        std::vector<bool> taken(halves.size(), false);

        for (size_t start = 0; start < halves.size(); ++start) {
            if (taken[start])
                continue;

            std::vector<int> loop;
            size_t current = start;

            do {
                const bool free = !taken[current] && loop.size() <= halves.size();
                require(
                    free,
                    "The pieces of a face split along its contact do not close into loops"
                );
                taken[current] = true;
                loop.push_back(int(current));
                current = next_half(current);
            } while (current != start);

            loops.push_back(std::move(loop));
        }
    }

    /// Set the polygon and area of every loop and the loop around every hole.
    void nest_loops() {

        for (const std::vector<int>& loop : loops) {
            polygons.emplace_back();

            for (int h : loop)
                polygons.back()
                    .insert(polygons.back().end(), halves[h].q.begin(), halves[h].q.end() - 1);

            areas.push_back(area(polygons.back()));
        }

        outer.assign(loops.size(), -1);

        for (size_t l = 0; l < loops.size(); ++l) {
            if (areas[l] > 0.0)
                continue;

            for (size_t o = 0; o < loops.size(); ++o)
                if (areas[o] > 0.0 && within(polygons[o], polygons[l][0]) &&
                    (outer[l] < 0 || areas[o] < areas[outer[l]]))
                    outer[l] = int(o);

            require(
                outer[l] >= 0,
                "A hole of a face split along its contact lies in no piece of it"
            );
        }
    }

    /// Return whether a point lies in the piece within a loop.
    bool in_piece(int loop, const Planar& q) const {

        if (!within(polygons[loop], q))
            return false;

        for (size_t l = 0; l < loops.size(); ++l)
            if (outer[l] == loop && within(polygons[l], q))
                return false;

        return true;
    }

    /// Return the range of the lead over a piece; throws where it does not look one way.
    Range lead_in(int loop, const Cut& cut) const {

        constexpr int N = 64;
        Range range;

        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                const Planar q{(i + 0.5) / N, (j + 0.5) / N};

                if (in_piece(loop, q))
                    range.add(cut.g(q));
            }

        const double with = range.most;
        const double against = -range.least;
        require(
            with > 0.0 || against > 0.0,
            "A piece of a face split along its contact is too thin to tell which way it looks"
        );
        const bool one_way = std::min(with, against) < 1e-3 * std::max(with, against) + 1e-5;
        require(one_way, "A face split along its contact still leads its motion in part");

        return range;
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Split solid
// ═══════════════════════════════════════════════════════════════════════════

/// Place where a contact ends on an edge.
struct Split {
    double s; // Part of the edge's length.
    int vertex; // Vertex made there.
};

/// Return whether a split comes before another along an edge.
bool lies_before(const Split& a, const Split& b) {
    return a.s < b.s;
}

/// Splits the faces of a solid that lead in part.
struct Splitter {
    const BRep& solid; // Solid, each face on a surface of its own.
    const Field& field; // What the faces are split along.
    double tolerance; // Tolerance of the result.
    std::vector<int>& leading; // Faces of the result that lead.
    std::vector<std::unique_ptr<Cut>> cuts = {}; // Contact of each face that leads in part.
    std::vector<bool> whole = {}; // Whether each other face leads.
    BRep b = BRep(); // Result.
    std::vector<std::vector<Split>> splits = {}; // Splits of each edge.
    std::vector<std::vector<int>> pieces = {}; // Pieces of each edge in the result.
    std::vector<std::vector<double>> bounds = {}; // Parts of the length the pieces lie between.
    std::vector<std::vector<BRepRef>> made_faces = {}; // Faces of the result by face.
    std::set<std::pair<int, int>> used = {}; // Edges with the surfaces their faces use them on.

    /// Find the contact on every face that leads in part; note where it sinks into the solid.
    void find_contacts(const std::vector<Mesh>& meshes, bool* sinks) {
        for (int f = 0; f < solid.face_count(); ++f) {
            const Range lead = lead_of(
                solid,
                f,
                meshes[f],
                field
            );
            cuts.push_back(nullptr);
            whole.push_back(
                lead.most > LEAST_LEAD && !(lead.least <= LEAST_LEAD && lead.most < 1e-3)
            );

            if (!(lead.least < -LEAST_LEAD && lead.most > LEAST_LEAD))
                continue;

            cuts[f] = std::make_unique<Cut>(solid, f, field);
            cuts[f]->trace();
            require(
                !cuts[f]->branches.empty(),
                "A face of the solid leads its motion in part, but no contact was found on it"
            );

            for (const Branch& branch : cuts[f]->branches)
                for (size_t i = 1; i + 1 < branch.q.size() && sinks; ++i)
                    *sinks = *sinks || cuts[f]->crossing(branch.q[i]) < -1e-6;
        }
    }

    /// Start the result with the geometry and vertices of the solid.
    void start() {

        b.name = solid.name;
        b.m_surfaces = solid.m_surfaces;
        b.m_curves_3d = solid.m_curves_3d;
        b.m_curves_2d = solid.m_curves_2d;
        b.m_vertices = solid.m_vertices;
        splits.resize(solid.edge_count());
        pieces.resize(solid.edge_count());
        bounds.resize(solid.edge_count());
        made_faces.resize(solid.face_count());
    }

    /// Split an edge without a curve where a contact ends on it.
    void split_pole(Root& root, int e) {

        root.vertex = solid.m_edges[e].start_vertex;

        for (const Split& split : splits[e])
            if (std::abs(split.s - root.s) < 1e-9)
                return;

        splits[e].push_back({root.s, root.vertex});
    }

    /// Split an edge where a contact ends on it, at a vertex already made there or a new one.
    void split_edge(const Cut& cut, Root& root, int e) {

        const BRepEdge& edge = solid.m_edges[e];
        const Curve& c = solid.m_curves_3d[edge.curve_3d_index];
        const std::pair<double, double> range = solid.edge_range(e);
        const double span = range.second - range.first;
        const Point p = c.point_at(range.first + span * root.s);
        const double same = std::max(10.0 * tolerance, 1e-8 * field.size);

        for (const Split& split : splits[e])
            if (c.point_at(range.first + span * split.s).distance(p) < same)
                root.vertex = split.vertex;

        if (root.vertex >= 0)
            return;

        const double off = 2.0 * p.distance(cut.point(root.q));
        root.vertex = b.add_vertex(p, std::max({edge.tolerance, tolerance, off}));
        splits[e].push_back({root.s, root.vertex});
    }

    /// Split the edges where contacts end on them.
    void split_edges() {
        for (const std::unique_ptr<Cut>& cut : cuts) {
            if (!cut)
                continue;

            for (Root& root : cut->roots) {
                if (root.vertex >= 0 || !root.taken)
                    continue;

                const int e = cut->uses[root.use].edge;

                if (solid.m_edges[e].degenerated)
                    split_pole(root, e);
                else
                    split_edge(*cut, root, e);
            }
        }
    }

    /// Return the part of a range between two parts of its length.
    std::array<double, 2> part_of(
        const std::pair<double, double>& range,
        double a,
        double c
    ) const {

        const double span = range.second - range.first;

        return {range.first + span * a, range.first + span * c};
    }

    /// Add one piece of an edge between two bounds.
    void add_piece(int e, size_t k) {

        const BRepEdge& edge = solid.m_edges[e];
        const double a = bounds[e][k];
        const double c = bounds[e][k + 1];
        const bool cut_here = bounds[e].size() > 2;
        int start = edge.start_vertex;
        int end = edge.end_vertex;

        if (k > 0)
            start = splits[e][k - 1].vertex;

        if (k + 2 < bounds[e].size())
            end = splits[e][k].vertex;

        std::array<double, 2> range = edge.range;

        if (cut_here && !edge.degenerated)
            range = part_of(solid.edge_range(e), a, c);

        const int made = b.add_edge(
            edge.curve_3d_index,
            start,
            end,
            edge.tolerance,
            range
        );

        for (BRepCurveOnSurface p : edge.pcurves) {
            const std::pair<double, double> first = solid.pcurve_range(p, false);

            if (cut_here && p.curve_2d_index_2 >= 0)
                p.range_2 = part_of(solid.pcurve_range(p, true), a, c);

            if (cut_here)
                p.range = part_of(first, a, c);

            b.m_edges[made].pcurves.push_back(p);
        }

        pieces[e].push_back(made);
    }

    /// Add the pieces of every edge along it.
    void add_pieces() {
        for (int e = 0; e < solid.edge_count(); ++e) {
            std::sort(splits[e].begin(), splits[e].end(), lies_before);
            bounds[e].push_back(0.0);

            for (const Split& split : splits[e])
                bounds[e].push_back(split.s);

            bounds[e].push_back(1.0);

            for (size_t k = 0; k + 1 < bounds[e].size(); ++k)
                add_piece(e, k);
        }
    }

    /// Return the pieces of an edge in the order a use walks them.
    std::vector<BRepRef> chain(const BRepRef& r) const {

        std::vector<BRepRef> refs;

        for (int piece : pieces[r.index])
            refs.push_back({piece, r.orientation});

        if (r.orientation == R)
            std::reverse(refs.begin(), refs.end());

        return refs;
    }

    /// Add a face that is not split.
    void add_whole_face(int f) {

        const BRepFace& face = solid.m_faces[f];
        std::vector<BRepRef> wires;

        for (const BRepRef& w : face.wires) {
            std::vector<BRepRef> refs;

            for (const BRepRef& r : solid.m_wires[w.index].edges)
                for (const BRepRef& piece : chain(r)) {
                    refs.push_back(piece);
                    used.insert({piece.index, face.surface_index});
                }

            wires.push_back({b.add_wire(refs), w.orientation});
        }

        const int made = b.add_face(face.surface_index, wires, face.tolerance);
        b.m_faces[made].facecolor = face.facecolor;
        made_faces[f].push_back({made, F});

        if (whole[f])
            leading.push_back(made);
    }

    /// Add the pieces of a use's edge as halves.
    void add_use_halves(const Cut& cut, const EdgeUse& use, Pieces& made) const {

        const int e = use.edge;
        const size_t count = pieces[e].size();

        for (size_t i = 0; i < count; ++i) {
            size_t k = i;

            if (!use.forward)
                k = count - 1 - i;

            double a = bounds[e][k];
            double c = bounds[e][k + 1];
            Half h;
            h.edge = pieces[e][k];

            if (!use.forward) {
                h.orientation = R;
                std::swap(a, c);
            }

            const int m = std::max(4, int(std::ceil(96.0 * std::abs(c - a))));
            h.q.push_back(cut.at(use, a));
            h.q.push_back(cut.at(use, a + (c - a) * 1e-3));

            for (int j = 1; j < m; ++j)
                h.q.push_back(cut.at(use, a + (c - a) * j / m));

            h.q.push_back(cut.at(use, c - (c - a) * 1e-3));
            h.q.push_back(cut.at(use, c));
            made.add(std::move(h));
        }
    }

    /// Raise the tolerance of a vertex to reach an end of a curve.
    void reach_vertex(int vertex, const Point& end) {

        BRepVertex& v = b.m_vertices[vertex];
        v.tolerance = std::max(v.tolerance, 2.0 * end.distance(v.point));
    }

    /// Add the edge of a branch and its two halves.
    void add_branch(
        const Cut& cut,
        Branch& branch,
        int f,
        Pieces& made
    ) {

        const double target = std::max(0.5 * tolerance, 5e-9 * field.size);
        const Fitted fitted = BranchFit(cut, branch, target).fit();
        const int pcurve = b.add_curve_2d(fitted.pcurve);
        const Point start = fitted.world.point_at(fitted.world.domain().first);
        const Point end = fitted.world.point_at(fitted.world.domain().second);
        int first = -1;
        int last = -1;

        if (branch.from < 0) {
            first = b.add_vertex(start, tolerance);
            last = first;
        } else {
            first = cut.roots[branch.from].vertex;
            last = cut.roots[branch.to].vertex;
        }

        reach_vertex(first, start);

        if (last != first)
            reach_vertex(last, end);

        branch.edge = b.add_edge(
            b.add_curve_3d(fitted.world),
            first,
            last,
            std::max(tolerance, 2.0 * fitted.deviation)
        );
        made.add({branch.edge, F, branch.q});
        made.add({branch.edge, R, std::vector<Planar>(branch.q.rbegin(), branch.q.rend())});
        Half& back = made.halves.back();
        const Half& forth = made.halves[made.halves.size() - 2];
        back.start = forth.end;
        back.end = forth.start;
        b.add_pcurve(branch.edge, -1 - f, pcurve);
    }

    /// Return the wire of a loop and give its edges pcurves on a surface.
    BRepRef loop_wire(
        const Pieces& made,
        const std::vector<int>& loop,
        int f,
        int surface
    ) {

        std::vector<BRepRef> refs;

        for (int h : loop) {
            const Half& half = made.halves[h];
            refs.push_back({half.edge, half.orientation});
            BRepEdge& e = b.m_edges[half.edge];

            if (!pcurve_on(e, surface)) {
                const BRepCurveOnSurface* on = pcurve_on(e, -1 - f);

                if (!on)
                    on = pcurve_on(e, solid.m_faces[f].surface_index);

                BRepCurveOnSurface own = *on;
                own.surface_index = surface;
                e.pcurves.push_back(own);
            }

            used.insert({half.edge, surface});
        }

        return {b.add_wire(refs), F};
    }

    /// Add the pieces of a face that is split along its contact.
    void add_split_face(int f) {

        const BRepFace& face = solid.m_faces[f];
        Cut& cut = *cuts[f];
        Pieces made;

        for (const EdgeUse& use : cut.uses)
            add_use_halves(cut, use, made);

        for (Branch& branch : cut.branches)
            add_branch(
                cut,
                branch,
                f,
                made
            );

        made.join_loops();
        made.nest_loops();

        for (int o = 0; o < int(made.loops.size()); ++o) {
            if (made.areas[o] <= 0.0)
                continue;

            const Range lead = made.lead_in(o, cut);
            int surface = face.surface_index;

            if (!made_faces[f].empty())
                surface = b.add_surface(solid.m_surfaces[face.surface_index]);

            std::vector<BRepRef> wires;

            for (int l = 0; l < int(made.loops.size()); ++l) {
                if (l != o && made.outer[l] != o)
                    continue;

                const BRepRef wire = loop_wire(
                    made,
                    made.loops[l],
                    f,
                    surface
                );

                if (l == o)
                    wires.insert(wires.begin(), wire);
                else
                    wires.push_back(wire);
            }

            const int index = b.add_face(surface, wires, face.tolerance);
            made_faces[f].push_back({index, F});

            if (lead.most > -lead.least)
                leading.push_back(index);
        }
    }

    /// Add the faces of the result.
    void add_faces() {

        leading.clear();

        for (int f = 0; f < solid.face_count(); ++f) {
            if (cuts[f])
                add_split_face(f);
            else
                add_whole_face(f);
        }
    }

    /// Drop the pcurves no face uses.
    void drop_unused_pcurves() {
        for (int e = 0; e < b.edge_count(); ++e) {
            std::vector<BRepCurveOnSurface> kept;

            for (const BRepCurveOnSurface& p : b.m_edges[e].pcurves)
                if (used.count({e, p.surface_index}))
                    kept.push_back(p);

            b.m_edges[e].pcurves = std::move(kept);
        }
    }

    /// Add the shells and solids of the result.
    void add_solids() {

        std::vector<int> shells;

        for (const BRepShell& shell : solid.m_shells) {
            std::vector<BRepRef> refs;

            for (const BRepRef& r : shell.faces)
                for (const BRepRef& made : made_faces[r.index])
                    refs.push_back({made.index, r.orientation});

            shells.push_back(b.add_shell(refs));
        }

        for (const BRepSolid& s : solid.m_solids) {
            std::vector<BRepRef> refs;

            for (const BRepRef& r : s.shells)
                refs.push_back({shells[r.index], r.orientation});

            b.add_solid(refs);
        }
    }
};

/// Return a solid split where the field changes sign; `leading` takes the positive faces.
BRep split(
    const BRep& given,
    Field field,
    std::vector<int>& leading,
    double tolerance,
    bool* sinks
) {

    require(given.is_solid(), "A sweep of a solid needs a solid");
    const BRep solid = with_own_surfaces(given);
    const std::vector<Mesh> meshes = solid.face_meshes();
    field.measure(meshes);
    require(field.fastest > 0.0 && field.size > 0.0, "The solid does not move");
    Splitter splitter{solid, field, tolerance, leading};
    splitter.find_contacts(meshes, sinks);
    splitter.start();
    splitter.split_edges();
    splitter.add_pieces();
    splitter.add_faces();
    splitter.drop_unused_pcurves();
    splitter.add_solids();
    brep_make::checked(splitter.b, "The solid split along its contact with the motion");

    return std::move(splitter.b);
}

/// Return whether a branch leaves the plane through its start, middle and farthest point.
bool leaves_plane(const Cut& cut, const Branch& branch) {

    const Point a = cut.point(branch.q.front());
    const Point m = cut.point(branch.q[branch.q.size() / 2]);
    const double size = cut.field.size;
    Vector normal(0, 0, 0);

    for (const Planar& q : branch.q) {
        const Vector candidate = (m - a).cross(cut.point(q) - a);

        if (candidate.magnitude() > normal.magnitude())
            normal = candidate;
    }

    if (normal.magnitude() < 1e-9 * size * size)
        return false;

    for (const Planar& q : branch.q)
        if (std::abs((cut.point(q) - a).dot(normal.normalized())) > 1e-7 * size)
            return true;

    return false;
}

/// Return whether the contact on a face lies in no plane; false where it cannot be followed.
bool contact_curved(const BRep& solid, int f, const Field& field) {

    try {
        Cut cut(solid, f, field);
        cut.trace();

        for (const Branch& branch : cut.branches)
            if (leaves_plane(cut, branch))
                return true;
    } catch (const std::runtime_error&) {
        return false;
    }

    return false;
}

BRep split_along_contact_impl(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    std::vector<int>& leading,
    double tolerance,
    bool* sinks
) {
    return split(
        solid,
        Field{velocity},
        leading,
        tolerance,
        sinks
    );
}

bool curved_contact_impl(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity
) {

    const std::vector<Mesh> meshes = solid.face_meshes();
    Field field{velocity};
    field.measure(meshes);

    if (!(field.fastest > 0.0 && field.size > 0.0))
        return false;

    for (int f = 0; f < solid.face_count(); ++f) {
        const Range lead = lead_of(
            solid,
            f,
            meshes[f],
            field
        );

        if (lead.least >= -LEAST_LEAD || lead.most <= LEAST_LEAD)
            continue;

        if (contact_curved(solid, f, field))
            return true;
    }

    return false;
}

// ═══════════════════════════════════════════════════════════════════════════
// Shell of a sweep
// ═══════════════════════════════════════════════════════════════════════════

/// Return where the motion of a velocity field has carried things after a time.
Xform motion(const std::function<Vector(const Point&)>& velocity, double t) {

    const Vector b = velocity(Point(0, 0, 0));
    const Vector dx = velocity(Point(1, 0, 0)) - b;
    const Vector dy = velocity(Point(0, 1, 0)) - b;
    const Vector w(dy[2], -dx[2], dx[1]);
    const double rate = w.magnitude();

    if (rate <= 1e-14)
        return Xform::translation(b[0] * t, b[1] * t, b[2] * t);

    const Vector k = w * (1.0 / rate);
    const Vector on = w.cross(b) * (1.0 / (rate * rate));
    const Vector up = on + k * (b.dot(k) * t);
    const Xform back = Xform::translation(-on[0], -on[1], -on[2]);

    return Xform::translation(up[0], up[1], up[2]) * (Xform::rotation(k, rate * t) * back);
}

/// A mesh with the box its deep points lie in.
struct DeepSolid {
    const Mesh& mesh; // Mesh of the solid.
    Extent extent; // Box of its vertices.
    double depth; // Depth that counts as inside.

    /// Return whether a point lies deep inside.
    bool holds(const Point& x) const {

        for (int d = 0; d < 3; ++d)
            if (!(x[d] > extent.low[d] + depth && x[d] < extent.high[d] - depth))
                return false;

        return bop::winding(mesh, x) > 0.5 && std::get<2>(Closest::mesh_point(mesh, x)) > depth;
    }
};

/// Return whether the motion carries a point of the leading faces back into the solid.
bool sweeps_twice(
    const BRep& solid,
    const BRep& piece,
    const std::vector<int>& leading,
    const std::function<Vector(const Point&)>& velocity,
    double extent
) {

    DeepSolid deep{solid.mesh(), Extent(), 0.0};

    for (const Point& p : deep.mesh.to_vertices_and_faces().first)
        deep.extent.add(p);

    const double size = deep.extent.size();
    deep.depth = 6e-3 * size;
    std::vector<Point> points;
    double fastest = 0.0;
    const std::vector<Mesh> meshes = piece.face_meshes();

    for (int f : leading)
        for (const Point& p : meshes[f].to_vertices_and_faces().first) {
            points.push_back(p);
            fastest = std::max(fastest, velocity(p).magnitude());
        }

    if (!(fastest > 0.0))
        return false;

    const int steps = std::clamp(int(std::ceil(extent * fastest / (0.02 * size))), 1, 100000);
    const size_t stride = std::max<size_t>(1, points.size() * size_t(steps) / 4000000);
    std::vector<Xform> carried;

    for (int j = 1; j <= steps; ++j)
        carried.push_back(motion(velocity, extent * j / steps));

    for (size_t i = 0; i < points.size(); i += stride)
        for (const Xform& on : carried)
            if (deep.holds(on.transform_point(points[i])))
                return true;

    return false;
}

/// Return the edges with a curve that the wires of a face use.
std::vector<int> edges_of(const BRep& b, int f) {

    std::vector<int> edges;

    for (const BRepRef& w : b.m_faces[f].wires)
        for (const BRepRef& r : b.m_wires[w.index].edges)
            if (!b.m_edges[r.index].degenerated)
                edges.push_back(r.index);

    return edges;
}

/// Return whether every end of a face's edges lies at a vertex of another BRep.
bool lies_on(
    const BRep& body,
    int f,
    const BRep& where,
    double tolerance
) {

    std::vector<int> corners;

    for (const BRepRef& w : body.m_faces[f].wires)
        for (const BRepRef& r : body.m_wires[w.index].edges) {
            corners.push_back(body.m_edges[r.index].start_vertex);
            corners.push_back(body.m_edges[r.index].end_vertex);
        }

    for (int v : corners) {
        bool found = false;

        for (size_t i = 0; i < where.m_vertices.size() && !found; ++i)
            found = where.m_vertices[i].point.distance(body.m_vertices[v].point) <= tolerance;

        if (!found)
            return false;
    }

    return true;
}

/// Sweeps the leading faces of a split solid.
struct ContactSweep {
    const BRep& solid; // Solid.
    const BRep& piece; // Solid split along its contact.
    const std::function<Vector(const Point&)>& velocity; // Velocity at a point.
    const std::vector<int>& leading; // Leading faces.
    double tolerance; // Tolerance of the result.
    std::vector<bool> leads = {}; // Whether each face leads.
    std::vector<std::vector<int>> by_edge = {}; // Leading faces at each edge.
    std::vector<BRep> parts = {}; // Faces of the result.

    /// Note the leading faces at each edge.
    void prepare() {

        leads.assign(piece.face_count(), false);
        by_edge.resize(piece.edge_count());

        for (int f : leading)
            leads[f] = true;

        for (int f : leading)
            for (int e : edges_of(piece, f))
                by_edge[e].push_back(f);
    }

    /// Require that no point of an edge moves off a trailing face into the solid.
    void check_edge(int e, int face, double step) const {

        const Surface& s = piece.m_surfaces[piece.m_faces[face].surface_index];
        const double out = sign_if(piece.face_orientation(face) == F);
        const Curve c = piece.edge_curve(e);
        const std::pair<double, double> domain = c.domain();

        for (double part : {0.2, 0.5, 0.8}) {
            const Point p = c.point_at(domain.first + (domain.second - domain.first) * part);
            const Vector v = velocity(p);
            const std::pair<double, double> uv = s.closest_parameters(p);

            if (v.magnitude() < 1e-12 ||
                s.normal_at(uv.first, uv.second).dot(v) * out > -1e-6 * v.magnitude())
                continue;

            const bool outside = bop::winding(solid.mesh(), p + v.normalized() * step) < 0.5;
            require(outside, "What a concave edge of the solid sweeps sinks into the solid");
        }
    }

    /// Require that no concave edge between a leading and a trailing face sweeps into the solid.
    void check_edges() const {

        Extent extent;

        for (const BRepVertex& v : piece.m_vertices)
            extent.add(v.point);

        for (int e = 0; e < piece.edge_count(); ++e) {
            if (by_edge[e].size() != 1 || piece.m_edges[e].degenerated)
                continue;

            for (const BRepRef& f : piece.edge_faces(e))
                if (!leads[f.index])
                    check_edge(e, f.index, 1e-3 * extent.size());
        }
    }

    /// Return the number of parts the motion is swept in, by the control points of the edges.
    int span_count(int most) const {

        int heavy = 0;

        for (int e = 0; e < piece.edge_count(); ++e) {
            if (by_edge[e].size() != 1)
                continue;

            const Curve& c = piece.m_curves_3d[piece.m_edges[e].curve_3d_index];

            if (c.kind() == Curve::Kind::Nurbs)
                heavy = std::max(heavy, c.nurbs().cv_count());
        }

        return std::clamp((heavy + 47) / 48, 1, most);
    }

    /// Return the leading faces connected with one, marking them as taken.
    std::vector<int> connected(int start, std::vector<bool>& taken) const {

        std::vector<int> faces{start};
        taken[start] = true;

        for (size_t q = 0; q < faces.size(); ++q)
            for (int e : edges_of(piece, faces[q]))
                for (int next : by_edge[e])
                    if (!taken[next]) {
                        taken[next] = true;
                        faces.push_back(next);
                    }

        return faces;
    }

    /// Add what a sheet sweeps, without the sheets between the parts of the motion.
    void add_sheet(
        const BRep& sheet,
        const std::function<BRep(const BRep&, double)>& sweep,
        double extent,
        int spans
    ) {

        BRep from = sheet;

        for (int k = 0; k < spans; ++k) {
            const bool last = k + 1 == spans;
            BRep to = sheet;
            to.transform(motion(velocity, extent * (k + 1) / spans));
            const BRep body = sweep(from, extent / spans);
            std::vector<int> keep;

            for (int f = 0; f < body.face_count(); ++f)
                if (!lies_on(
                    body,
                    f,
                    from,
                    tolerance
                ) &&
                    (last ||
                    !lies_on(
                        body,
                        f,
                        to,
                        tolerance
                    )))
                    keep.push_back(f);

            int sheets = 2;

            if (last)
                sheets = 1;

            const bool found = int(keep.size()) + sheet.face_count() * sheets == body.face_count();
            require(found, "The sheet is not found where its sweep starts");
            parts.push_back(brep_sew::faces(body, keep));
            from = std::move(to);
        }
    }
};

BRep through_contact_impl(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    const std::function<BRep(const BRep&, double)>& sweep,
    double extent,
    double tolerance,
    int spans
) {

    require(extent > 0.0 && spans > 0, "A sweep along a contact needs how far the motion goes");
    std::vector<int> leading;
    bool sinks = false;
    const BRep piece = split_along_contact_impl(
        solid,
        velocity,
        leading,
        tolerance,
        &sinks
    );
    require(!sinks, "What a contact of the solid with its motion sweeps sinks into the solid");
    ContactSweep contact{solid, piece, velocity, leading, tolerance};
    contact.prepare();
    contact.check_edges();
    const bool twice = sweeps_twice(
        solid,
        piece,
        leading,
        velocity,
        extent
    );
    require(!twice, "The faces of the solid that lead its motion sweep a place twice");
    std::vector<int> rest;

    for (int f = 0; f < piece.face_count(); ++f)
        if (!contact.leads[f])
            rest.push_back(f);

    contact.parts.push_back(brep_sew::faces(piece, rest));
    const int count = contact.span_count(spans);
    std::vector<bool> taken(piece.face_count(), false);

    for (int start : leading)
        if (!taken[start])
            contact.add_sheet(
                brep_sew::faces(piece, contact.connected(start, taken)),
                sweep,
                extent,
                count
            );

    const BRep shell = brep_sew::solid(contact.parts, tolerance);
    brep_make::checked(shell, "The swept solid");

    return shell;
}

// ═══════════════════════════════════════════════════════════════════════════
// Part of a solid within a cylinder
// ═══════════════════════════════════════════════════════════════════════════

/// Return no velocity.
Vector still(const Point&) {
    return Vector(0, 0, 0);
}

/// Level that is zero on a cylinder.
struct RadiusLevel {
    Point origin; // Point on the axis.
    Vector w; // Unit axis.
    double reach; // Radius.
    double side; // 1 where positive inside, -1 where positive outside.

    /// Return the level at a point.
    double operator()(const Point& p) const {

        const Vector d = p - origin;

        return side * (1.0 - (d - w * d.dot(w)).magnitude() / reach);
    }
};

/// Return the edges some faces use once, each the way its face walks it.
std::vector<BRepRef> open_uses(
    const BRep& b,
    const std::vector<int>& faces,
    const std::vector<BRepOrientation>& orientations
) {

    std::vector<int> count(b.edge_count(), 0);
    std::vector<BRepRef> uses;

    for (size_t i = 0; i < faces.size(); ++i)
        for (const BRepRef& w : b.m_faces[faces[i]].wires)
            for (const BRepRef& r : b.wire_edges(w)) {
                if (b.m_edges[r.index].degenerated)
                    continue;

                if (++count[r.index] == 1)
                    uses.push_back({r.index, brep_compose(orientations[i], r.orientation)});
            }

    std::vector<BRepRef> open;

    for (const BRepRef& r : uses)
        if (count[r.index] == 1)
            open.push_back(r);

    return open;
}

/// Return the edges that close a sheet, each the way a closing face walks it.
std::vector<BRepRef> closing_uses(const BRep& sheet) {

    std::vector<int> faces;

    for (int f = 0; f < sheet.face_count(); ++f)
        faces.push_back(f);

    std::vector<BRepOrientation> orientations(sheet.face_count(), F);

    for (const BRepShell& shell : sheet.m_shells)
        for (const BRepRef& r : shell.faces)
            orientations[r.index] = r.orientation;

    std::vector<BRepRef> uses = open_uses(sheet, faces, orientations);

    for (BRepRef& use : uses)
        use.orientation = brep_reverse(use.orientation);

    return uses;
}

/// Return the vertex where a use starts or ends.
int use_vertex(const BRep& b, const BRepRef& use, bool last) {

    if ((use.orientation == F) == last)
        return b.m_edges[use.index].end_vertex;

    return b.m_edges[use.index].start_vertex;
}

/// A loop on a cylinder in its angle and height.
struct CylinderLoop {
    const Point& origin; // Point on the axis.
    const Vector& w; // Unit axis.
    const Vector& x; // Direction of angle 0.
    const Vector& y; // Direction of a quarter turn.
    std::vector<BRepRef> uses = {}; // Uses in order.
    std::vector<std::array<Point, 2>> ends = {}; // Angle and height at the ends of each.
    double angle = 0.0; // Angle reached.
    double area = 0.0; // Signed area so far.
    Range turn = {}; // Range of the angle.

    /// Follow the angle along a curve that a use runs.
    void follow(const Curve& c, const BRepRef& use) {

        const std::pair<double, double> domain = c.domain();
        Point from;
        Point last;

        for (int k = 0; k <= 32; ++k) {
            double t = domain.second - (domain.second - domain.first) * k / 32.0;

            if (use.orientation == F)
                t = domain.first + (domain.second - domain.first) * k / 32.0;

            const Vector d = c.point_at(t) - origin;
            double at = std::atan2(d.dot(y), d.dot(x));

            if (uses.empty() && k == 0) {
                angle = at;
                turn = {at, at};
            }

            at += TURN * std::round((angle - at) / TURN);
            const Point uv(at, d.dot(w), 0.0);

            if (k == 0)
                from = uv;
            else
                area += 0.5 * (last[0] * uv[1] - uv[0] * last[1]);

            angle = at;
            last = uv;
            turn.add(at);
        }

        uses.push_back(use);
        ends.push_back({from, last});
    }
};

/// Closes the loops a cylinder leaves open in a solid's faces.
struct CylinderCaps {
    const BRep& sheet; // Faces kept.
    const std::vector<BRepRef>& open; // Edges to close.
    const Point& origin; // Point on the axis.
    const Vector& w; // Unit axis.
    double reach; // Radius.
    double tolerance; // Tolerance of the result.
    Vector x; // Direction of angle 0.
    Vector y; // Direction of a quarter turn.
    BRep made; // Sheet with the closing faces.
    std::vector<bool> taken = {}; // Whether each edge is in a loop.

    /// Return the first free use that starts at a vertex, or the first of the loop.
    size_t use_from(int vertex, size_t first) const {

        for (size_t k = 0; k < open.size(); ++k)
            if ((k == first || !taken[k]) && use_vertex(sheet, open[k], false) == vertex)
                return k;

        throw std::runtime_error("The loops the reach cuts the solid along do not close");
    }

    /// Return the loop that starts with a use.
    CylinderLoop loop_from(size_t first) {

        CylinderLoop loop{origin, w, x, y};
        size_t current = first;

        do {
            require(!taken[current], "The loops the reach cuts the solid along do not close");
            taken[current] = true;
            loop.follow(sheet.edge_curve(open[current].index), open[current]);
            current = use_from(use_vertex(sheet, open[current], true), first);
        } while (current != first);

        const bool returns = std::abs(loop.ends.back()[1][0] - loop.ends.front()[0][0]) < 1e-6;
        const bool simple = returns && loop.turn.most - loop.turn.least < 0.9 * TURN;
        require(simple, "The reach cuts the solid along a loop that runs round the axis");

        return loop;
    }

    /// Add the face of the cylinder within a loop, its angles about the middle of the turn.
    int cap(const CylinderLoop& loop) {

        const double shift = 0.5 * (loop.turn.least + loop.turn.most) - 0.5 * TURN;
        const Vector start = x * std::cos(shift) + y * std::sin(shift);
        const int surface = made.add_surface(
            Surface::cylinder(
                origin,
                w,
                start,
                reach
            )
        );
        double loose = tolerance;
        std::vector<brep_make::Use> uses;

        for (size_t k = 0; k < loop.uses.size(); ++k) {
            const Point& from = loop.ends[k][0];
            const Point& to = loop.ends[k][1];
            brep_make::Use use;
            use.edge = loop.uses[k].index;
            use.orientation = loop.uses[k].orientation;
            use.from = Point(from[0] - shift, from[1], 0.0);
            use.to = Point(to[0] - shift, to[1], 0.0);
            uses.push_back(use);
            loose = std::max(loose, sheet.m_edges[use.edge].tolerance);
        }

        return brep_make::face(
            made,
            surface,
            {uses},
            loose
        )
            .index;
    }
};

/// Return a unit vector square to an axis.
Vector square_to(const Vector& w) {

    const Vector x = w.cross(Vector(1, 0, 0));

    if (x.magnitude() > 0.5)
        return x.normalized();

    return w.cross(Vector(0, 1, 0)).normalized();
}

/// Return a solid's part within a cylinder, or beyond it, by splitting its faces and closing them.
BRep cut_by_faces(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double reach,
    bool beyond,
    double tolerance
) {

    const std::function<Vector(const Point&)> velocity = still;
    const std::function<double(const Point&)> level =
        RadiusLevel{origin, w, reach, sign_if(!beyond)};
    std::vector<int> inside;
    const BRep piece = split(
        solid,
        Field{velocity, &level},
        inside,
        tolerance,
        nullptr
    );
    require(!inside.empty(), "The solid lies wholly beyond the reach");
    const BRep sheet = brep_sew::faces(piece, inside);
    const std::vector<BRepRef> open = closing_uses(sheet);
    require(!open.empty(), "The solid within the reach is not open where it was cut");
    const Vector x = square_to(w);
    CylinderCaps closing{sheet, open, origin, w, reach, tolerance, x, w.cross(x), sheet};
    closing.taken.assign(open.size(), false);
    std::vector<int> caps;

    for (size_t first = 0; first < open.size(); ++first) {
        if (closing.taken[first])
            continue;

        const CylinderLoop loop = closing.loop_from(first);
        const bool outermost = (beyond && loop.area < 0.0) || (!beyond && loop.area > 0.0);
        require(outermost, "The reach cuts the solid along a loop inside another");
        caps.push_back(closing.cap(loop));
    }

    const BRep part = brep_sew::solid({sheet, brep_sew::faces(closing.made, caps)}, tolerance);
    brep_make::checked(part, "The solid within the reach");

    return part;
}

/// Extent of a solid about an axis.
struct AxisExtent {
    Range distance{1e300, 0.0}; // Distance from the axis.
    Range height{1e300, -1e300}; // Position along it.
};

/// Return the extent of a solid's vertices and mesh about an axis.
AxisExtent span_about(const BRep& solid, const Point& origin, const Vector& w) {

    std::vector<Point> points = solid.mesh().to_vertices_and_faces().first;

    for (const BRepVertex& v : solid.m_vertices)
        points.push_back(v.point);

    AxisExtent extent;

    for (const Point& p : points) {
        const double z = (p - origin).dot(w);
        extent.distance.add(((p - origin) - w * z).magnitude());
        extent.height.add(z);
    }

    return extent;
}

/// Return the rotation of the z axis to a direction.
Xform rotation_to(const Vector& w) {

    const Vector z(0, 0, 1);
    const Vector tilt = z.cross(w);

    if (tilt.magnitude() > 1e-12)
        return Xform::rotation(tilt, std::atan2(tilt.magnitude(), z.dot(w)));

    if (z.dot(w) > 0.0)
        return Xform::identity();

    return Xform::rotation_x(TURN / 2.0);
}

/// Return a solid's part within a cylinder, or beyond it, by the boolean.
BRep cut_by_boolean(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double reach,
    bool beyond,
    double tolerance
) {

    const Range height = span_about(solid, origin, w).height;
    const double pad = 0.1 * (height.most - height.least) + 10.0 * tolerance;
    BRep cylinder = BRep::create_cylinder(reach, height.most - height.least + 2.0 * pad);
    const Point foot = origin + w * (height.least - pad);
    cylinder.transform(Xform::translation(foot[0], foot[1], foot[2]) * rotation_to(w));
    bop::Report report;
    BRep part;

    if (beyond)
        part = bop::apply(
            solid,
            cylinder,
            bop::Operation::Difference,
            0.0,
            &report
        );
    else
        part = bop::apply(
            cylinder,
            solid,
            bop::Operation::Intersection,
            0.0,
            &report
        );

    const bool made = report.failure.empty() && part.face_count() > 0 && part.is_solid();
    require(made, "The solid could not be cut to the reach");
    brep_make::checked(part, "The solid within the reach");

    return part;
}

/// Return whether every face is a plane or a quadric, or a torus.
bool closed_form(const BRep& solid) {

    for (const BRepFace& f : solid.m_faces) {
        const Surface::Kind kind = solid.m_surfaces[f.surface_index].kind();

        if (kind == Surface::Kind::Nurbs || kind == Surface::Kind::Revolution ||
            kind == Surface::Kind::Extrusion)
            return false;
    }

    return true;
}

/// Return a solid's part within a cylinder, or beyond it, by whichever way works.
BRep clipped(
    const BRep& solid,
    const Point& origin,
    const Vector& w,
    double reach,
    bool beyond,
    double tolerance
) {

    const bool boolean_first = closed_form(solid);

    try {
        if (boolean_first)
            return cut_by_boolean(
                solid,
                origin,
                w,
                reach,
                beyond,
                tolerance
            );

        return cut_by_faces(
            solid,
            origin,
            w,
            reach,
            beyond,
            tolerance
        );
    } catch (const std::runtime_error&) {
        if (boolean_first)
            return cut_by_faces(
                solid,
                origin,
                w,
                reach,
                beyond,
                tolerance
            );

        return cut_by_boolean(
            solid,
            origin,
            w,
            reach,
            beyond,
            tolerance
        );
    }
}

BRep screw_within_impl(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    double reach,
    double tolerance
) {

    require(solid.is_solid(), "A sweep of a solid needs a solid");
    require(
        reach > tolerance && axis.magnitude() > 1e-12,
        "A screw within a reach needs an axis and a reach"
    );
    const Vector w = axis.normalized();
    BRep part = solid;

    if (!(span_about(solid, origin, w).distance.most <= reach))
        part = clipped(
            solid,
            origin,
            w,
            reach,
            false,
            tolerance
        );

    return screw(
        part,
        origin,
        axis,
        pitch,
        angle,
        tolerance
    );
}

BRep turn_within_impl(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double angle,
    double least,
    double most,
    double tolerance
) {

    require(solid.is_solid(), "A sweep of a solid needs a solid");
    const bool usable = least >= 0.0 && most > least + tolerance && axis.magnitude() > 1e-12;
    require(usable, "A turn within a reach needs an axis and a reach");
    const Vector w = axis.normalized();
    BRep part = solid;

    if (span_about(part, origin, w).distance.least < least)
        part = clipped(
            part,
            origin,
            w,
            least,
            true,
            tolerance
        );

    if (span_about(part, origin, w).distance.most > most)
        part = clipped(
            part,
            origin,
            w,
            most,
            false,
            tolerance
        );

    return turn(
        part,
        origin,
        axis,
        angle,
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Shadow of a slide
// ═══════════════════════════════════════════════════════════════════════════

/// Plane with its own coordinates.
struct ShadowPlane {
    Point base; // Origin.
    Vector x; // First direction.
    Vector y; // Second direction.

    /// Return a derivative of a curve in the plane's coordinates.
    Planar at(const Curve& c, double t, int derivative) const {

        Vector v = c.evaluate(t, derivative)[derivative];

        if (derivative == 0)
            v = v - (base - Point(0, 0, 0));

        return {v.dot(x), v.dot(y)};
    }
};

/// An edge at the rim of the leading faces, cast along the slide onto a plane.
struct Cast {
    Curve curve; // Its curve there.
    bool forward = true; // Whether the leading face walks it the curve's way.
    std::vector<Planar> q; // Points along it.
    std::vector<double> cuts; // Parameters where other casts cross it.
};

/// Chord of a cast.
struct Chord {
    int cast; // Cast index.
    int k; // Index of its first point.
    double x0; // Lowest first coordinate.
    double x1; // Highest first coordinate.
};

/// Return whether a chord starts before another along the first coordinate.
bool starts_before(const Chord& a, const Chord& b) {
    return a.x0 < b.x0;
}

/// Parameters of a crossing of two casts.
struct CastPair {
    const ShadowPlane& plane; // Plane.
    const Curve& a; // First curve.
    const Curve& b; // Second curve.
    bool same; // Whether they are one cast.
    double size; // Size of the solid.
    double step_a; // Parameter length of a chord of the first.
    double step_b; // Parameter length of a chord of the second.
    double s = 0.0; // Parameter on the first.
    double t = 0.0; // Parameter on the second.
    double apart = 1e300; // Distance of the points there.

    /// Move both parameters to where the curves cross; return whether they do.
    bool polish() {

        const std::pair<double, double> range_a = a.domain();
        const std::pair<double, double> range_b = b.domain();

        for (int step = 0; step < 30; ++step) {
            const Planar p = plane.at(a, s, 0);
            const Planar q = plane.at(b, t, 0);
            const Planar dp = plane.at(a, s, 1);
            const Planar dq = plane.at(b, t, 1);
            apart = gap(p, q);
            const double det = dq[0] * dp[1] - dp[0] * dq[1];

            if (det == 0.0)
                break;

            const double ds = (dq[0] * (q[1] - p[1]) - dq[1] * (q[0] - p[0])) / det;
            const double dt = (dp[0] * (q[1] - p[1]) - dp[1] * (q[0] - p[0])) / det;
            s = std::clamp(s + ds, range_a.first, range_a.second);
            t = std::clamp(t + dt, range_b.first, range_b.second);
            const bool still_a = std::abs(ds) <= 1e-15 * (range_a.second - range_a.first);

            if (still_a && std::abs(dt) <= 1e-15 * (range_b.second - range_b.first))
                break;
        }

        const bool one_point = same && std::abs(s - t) <= 1e-3 * std::min(step_a, step_b);

        return apart <= 1e-9 * size && !one_point;
    }

    /// Return five points of a curve from a parameter on.
    std::array<Planar, 5> points_of(const Curve& c, double start, double end) const {

        std::array<Planar, 5> points;

        for (int k = 0; k <= 4; ++k)
            points[k] = plane.at(c, start + (end - start) * k / 4.0, 0);

        return points;
    }

    /// Narrow both ranges to the first two quarters whose chords cross; return whether some do.
    bool narrow(std::pair<double, double>& range_a, std::pair<double, double>& range_b) const {

        const std::array<Planar, 5> pa = points_of(a, range_a.first, range_a.second);
        const std::array<Planar, 5> pb = points_of(b, range_b.first, range_b.second);

        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                double u = 0.0;
                double v = 0.0;

                if (!segments_cross(
                    pa[i],
                    pa[i + 1],
                    pb[j],
                    pb[j + 1],
                    u,
                    v
                ))
                    continue;

                const double quarter_a = (range_a.second - range_a.first) / 4.0;
                const double quarter_b = (range_b.second - range_b.first) / 4.0;
                range_a.first += quarter_a * i;
                range_a.second = range_a.first + quarter_a;
                range_b.first += quarter_b * j;
                range_b.second = range_b.first + quarter_b;

                return true;
            }

        return false;
    }

    /// Find the crossing between ever shorter chords from two chords; return whether there is one.
    bool subdivide(int chord_a, int chord_b) {

        std::pair<double, double> range_a;
        std::pair<double, double> range_b;
        range_a.first = a.domain().first + step_a * chord_a;
        range_a.second = range_a.first + step_a;
        range_b.first = b.domain().first + step_b * chord_b;
        range_b.second = range_b.first + step_b;

        for (int level = 0; level < 14; ++level)
            if (!narrow(range_a, range_b))
                return false;

        const double middle_a = 0.5 * (range_a.first + range_a.second);
        const double middle_b = 0.5 * (range_b.first + range_b.second);
        s = middle_a;
        t = middle_b;

        if (polish())
            return true;

        s = middle_a;
        t = middle_b;
        apart = gap(plane.at(a, s, 0), plane.at(b, t, 0));

        return true;
    }

    /// Return whether both points lie at ends of their curves.
    bool at_ends() const {

        const std::pair<double, double> range_a = a.domain();
        const std::pair<double, double> range_b = b.domain();
        const double left_a = std::min(s - range_a.first, range_a.second - s);
        const double left_b = std::min(t - range_b.first, range_b.second - t);

        return left_a <= 1e-9 * (range_a.second - range_a.first) &&
            left_b <= 1e-9 * (range_b.second - range_b.first);
    }
};

/// Part of a cast on the outline of the shadow.
struct Arc {
    int cast; // Cast index.
    double t0; // Parameter where it starts along the curve.
    double t1; // Parameter where it ends along the curve.
    Planar start; // Point where the outline enters it.
    Planar end; // Point where the outline leaves it.
};

/// Loop of the outline.
struct OutlineLoop {
    std::vector<Curve> curves; // Curves end to start.
    std::vector<Planar> points; // Points along them.
};

/// What a solid casts along a slide onto a plane.
struct Shadow {
    ShadowPlane plane; // Plane.
    double size; // Size of the solid.
    double tolerance; // Tolerance of the result.
    std::vector<Cast> casts = {}; // Rim of the leading faces.
    std::vector<Arc> arcs = {}; // Parts on the outline.
    std::vector<OutlineLoop> outer = {}; // Outer loops.
    std::vector<OutlineLoop> holes = {}; // Holes.
    double loose = 0.0; // Largest gap closed between arcs.

    /// Cast an edge through a projection, unless it runs along the slide.
    void add_cast(Curve c, bool forward, const Xform& flat) {

        const std::pair<double, double> before = c.domain();
        double length = 0.0;
        Point last = flat.transform_point(c.point_at(before.first));

        for (int k = 1; k <= 16; ++k) {
            const double t = before.first + (before.second - before.first) * k / 16.0;
            const Point p = flat.transform_point(c.point_at(t));
            length += p.distance(last);
            last = p;
        }

        if (length <= tolerance)
            return;

        c.transform(flat);
        const std::pair<double, double> domain = c.domain();
        const int steps = std::clamp(int(std::ceil(length / (2e-3 * size))), 8, 20000);
        Cast cast{c, forward, {}, {}};

        for (int k = 0; k <= steps; ++k)
            cast.q.push_back(
                plane.at(c, domain.first + (domain.second - domain.first) * k / steps, 0)
            );

        casts.push_back(std::move(cast));
    }

    /// Note where two casts cross near two of their chords.
    void cross(const Chord& ca, const Chord& cb) {

        if (ca.cast == cb.cast && std::abs(ca.k - cb.k) <= 1)
            return;

        Cast& a = casts[ca.cast];
        Cast& b = casts[cb.cast];
        double u = 0.0;
        double v = 0.0;

        if (!segments_cross(
            a.q[ca.k],
            a.q[ca.k + 1],
            b.q[cb.k],
            b.q[cb.k + 1],
            u,
            v
        ))
            return;

        const std::pair<double, double> range_a = a.curve.domain();
        const std::pair<double, double> range_b = b.curve.domain();
        const double step_a = (range_a.second - range_a.first) / (a.q.size() - 1);
        const double step_b = (range_b.second - range_b.first) / (b.q.size() - 1);
        CastPair pair{plane, a.curve, b.curve, ca.cast == cb.cast, size, step_a, step_b};
        pair.s = range_a.first + step_a * (ca.k + u);
        pair.t = range_b.first + step_b * (cb.k + v);

        if (!pair.polish() && !pair.subdivide(ca.k, cb.k))
            return;

        if (pair.apart > 1e-9 * size || pair.at_ends())
            return;

        a.cuts.push_back(pair.s);
        b.cuts.push_back(pair.t);
    }

    /// Note where the casts cross one another.
    void cross_all() {

        std::vector<Chord> chords;

        for (int c = 0; c < int(casts.size()); ++c)
            for (int k = 0; k + 1 < int(casts[c].q.size()); ++k) {
                const double first = casts[c].q[k][0];
                const double second = casts[c].q[k + 1][0];
                chords.push_back({c, k, std::min(first, second), std::max(first, second)});
            }

        std::sort(chords.begin(), chords.end(), starts_before);

        for (size_t i = 0; i < chords.size(); ++i)
            for (size_t j = i + 1; j < chords.size() && chords[j].x0 <= chords[i].x1; ++j)
                cross(chords[i], chords[j]);
    }

    /// Return how many times the leading faces cover a point.
    int covered(const Planar& p) const {

        int turns = 0;

        for (const Cast& cast : casts)
            for (size_t k = 0; k + 1 < cast.q.size(); ++k) {
                const Planar& a = cast.q[k + size_t(!cast.forward)];
                const Planar& b = cast.q[k + size_t(cast.forward)];
                const double side = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);

                if (a[1] <= p[1] && b[1] > p[1] && side > 0.0)
                    ++turns;
                else if (a[1] > p[1] && b[1] <= p[1] && side < 0.0)
                    --turns;
            }

        return turns;
    }

    /// Return whether nothing is cast just outside the middle of a part of a cast.
    bool on_outline(const Cast& cast, double t0, double t1) const {

        const std::pair<double, double> domain = cast.curve.domain();
        const double middle = 0.5 * (t0 + t1);
        const Planar p = plane.at(cast.curve, middle, 0);
        const Planar v = plane.at(cast.curve, middle, 1);
        const double speed = std::hypot(v[0], v[1]) * sign_if(cast.forward);

        if ((t1 - t0) * std::abs(speed) <= tolerance || speed == 0.0)
            return false;

        const int steps = int(cast.q.size()) - 1;
        const int chord = std::min(
            steps - 1,
            int((middle - domain.first) / (domain.second - domain.first) * steps)
        );
        const double sag = to_segment(p, cast.q[chord], cast.q[chord + 1]);
        const double off = std::max(1e-7 * size, 8.0 * sag);

        return covered({p[0] + v[1] / speed * off, p[1] - v[0] / speed * off}) == 0;
    }

    /// Collect the parts of the casts that lie on the outline.
    void find_arcs() {
        for (int c = 0; c < int(casts.size()); ++c) {
            Cast& cast = casts[c];
            const std::pair<double, double> domain = cast.curve.domain();
            cast.cuts.push_back(domain.first);
            cast.cuts.push_back(domain.second);
            std::sort(cast.cuts.begin(), cast.cuts.end());

            for (size_t k = 0; k + 1 < cast.cuts.size(); ++k) {
                const double t0 = cast.cuts[k];
                const double t1 = cast.cuts[k + 1];

                if (t1 - t0 <= 1e-9 * (domain.second - domain.first) || !on_outline(cast, t0, t1))
                    continue;

                Arc arc{c, t0, t1, plane.at(cast.curve, t0, 0), plane.at(cast.curve, t1, 0)};

                if (!cast.forward)
                    std::swap(arc.start, arc.end);

                arcs.push_back(arc);
            }
        }
    }

    /// Append an arc to a loop.
    void append(const Arc& arc, OutlineLoop& loop) const {

        const Cast& cast = casts[arc.cast];

        for (int k = 0; k < 64; ++k) {
            double t = arc.t1 - (arc.t1 - arc.t0) * k / 64.0;

            if (cast.forward)
                t = arc.t0 + (arc.t1 - arc.t0) * k / 64.0;

            loop.points.push_back(plane.at(cast.curve, t, 0));
        }

        Curve c = cast.curve;
        c.set_domain(arc.t0, arc.t1);

        if (!cast.forward)
            c.reverse();

        loop.curves.push_back(std::move(c));
    }

    /// Join the arcs end to start into loops.
    void join_loops() {

        std::vector<bool> used(arcs.size(), false);
        loose = tolerance;

        for (size_t first = 0; first < arcs.size(); ++first) {
            if (used[first])
                continue;

            OutlineLoop loop;
            size_t current = first;

            do {
                used[current] = true;
                append(arcs[current], loop);
                size_t next = arcs.size();
                double nearest = 1e-6 * size;

                for (size_t k = 0; k < arcs.size(); ++k) {
                    const double apart = gap(arcs[k].start, arcs[current].end);

                    if ((k == first || !used[k]) && apart <= nearest) {
                        nearest = apart;
                        next = k;
                    }
                }

                require(
                    next < arcs.size(),
                    "The outline of what the solid casts along the slide does not close"
                );
                loose = std::max(loose, 2.0 * nearest);
                current = next;
            } while (current != first);

            if (area(loop.points) > 0.0)
                outer.push_back(std::move(loop));
            else
                holes.push_back(std::move(loop));
        }

        require(!outer.empty(), "The solid casts nothing along the slide");
    }

    /// Return the holes whose smallest outer loop is the one given.
    std::vector<std::vector<Curve>> holes_in(size_t loop) const {

        std::vector<std::vector<Curve>> inside;

        for (const OutlineLoop& hole : holes) {
            size_t about = outer.size();

            for (size_t k = 0; k < outer.size(); ++k) {
                if (!within(outer[k].points, hole.points[0]))
                    continue;

                if (about == outer.size() || area(outer[k].points) < area(outer[about].points))
                    about = k;
            }

            if (about == loop)
                inside.push_back(hole.curves);
        }

        return inside;
    }

    /// Return the room over the shadow along a vector.
    BRep room(const Vector& along) const {

        BRep swept;

        for (size_t i = 0; i < outer.size(); ++i) {
            BRep part = extrude(face(outer[i].curves, holes_in(i), loose), along, tolerance);

            if (i == 0) {
                swept = std::move(part);
                continue;
            }

            bop::Report report;
            swept = bop::apply(
                swept,
                part,
                bop::Operation::Union,
                0.0,
                &report
            );
            require(
                report.failure.empty(),
                "The rooms the solid sweeps between the planes could not be united"
            );
        }

        return swept;
    }
};

/// Return the projection along d onto the plane through a point with normal n.
Xform projection_along(const Vector& d, const Point& base, const Vector& n) {

    Xform flat = Xform::identity();

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j)
            flat(i, j) -= d[i] * n[j] / d.dot(n);

        flat(i, 3) = d[i] * (base - Point(0, 0, 0)).dot(n) / d.dot(n);
    }

    return flat;
}

/// Constant velocity.
struct Steady {
    Vector v; // Velocity.

    /// Return the velocity at any point.
    Vector operator()(const Point&) const {
        return v;
    }
};

/// Return the edges between the faces that lead a slide and the rest, as a leading face walks them.
std::vector<BRepRef> leading_rim(const BRep& piece, const std::vector<int>& leading) {

    std::vector<BRepOrientation> orientations;

    for (int f : leading)
        orientations.push_back(piece.face_orientation(f));

    return open_uses(piece, leading, orientations);
}

/// Return a square prism about a point of a plane, up from the plane along its normal.
BRep prism(
    const Point& o,
    const Vector& x,
    const Vector& y,
    const Vector& up
) {

    const std::vector<Point> corners = {o - x - y, o + x - y, o + x + y, o - x + y};

    return extrude(face(polygon(corners)), up);
}

/// Extent of a solid across the planes of a slide.
struct SlideExtent {
    Extent box; // Box of its points.
    Range height{1e300, -1e300}; // Position along the planes' normal.
};

/// Return the extent of a solid's vertices and mesh.
SlideExtent slide_extent(const BRep& solid, const Point& origin, const Vector& n) {

    std::vector<Point> points = solid.mesh().to_vertices_and_faces().first;

    for (const BRepVertex& v : solid.m_vertices)
        points.push_back(v.point);

    SlideExtent extent;

    for (const Point& p : points) {
        extent.box.add(p);
        extent.height.add((p - origin).dot(n));
    }

    return extent;
}

/// Return the plane through a point with a unit normal.
ShadowPlane plane_across(const Point& base, const Vector& n) {

    Vector aside(0, 1, 0);

    if (std::abs(n[0]) < 0.9)
        aside = Vector(1, 0, 0);

    const Vector x = (aside - n * aside.dot(n)).normalized();

    return {base, x, n.cross(x)};
}

/// Return what a whole solid sweeps, cut to a room of a height over a plane.
BRep slide_cut(
    const BRep& solid,
    const Vector& direction,
    const ShadowPlane& plane,
    const Vector& n,
    double height,
    const Extent& box,
    double tolerance
) {

    const Point middle = box.low + (box.high - box.low) * 0.5;
    const double r = 2.0 * (box.size() + direction.magnitude());
    const Point foot = middle - n * (middle - plane.base).dot(n);
    const BRep between = prism(
        foot,
        plane.x * r,
        plane.y * r,
        n * height
    );
    const BRep swept = slide(solid, direction, tolerance);
    bop::Report report;
    const BRep part = bop::apply(
        swept,
        between,
        bop::Operation::Intersection,
        0.0,
        &report
    );
    require(report.failure.empty(), "What the solid sweeps could not be cut to the planes");

    return part;
}

BRep slide_within_impl(
    const BRep& solid,
    const Vector& direction,
    const Point& origin,
    const Vector& normal,
    double from,
    double to,
    double tolerance
) {

    require(solid.is_solid(), "A sweep of a solid needs a solid");
    require(
        normal.magnitude() > 1e-12 && to > from + tolerance,
        "A slide between two planes needs two planes apart"
    );
    const Vector n = normal.normalized();
    const Vector d = direction.normalized();
    const double rise = direction.dot(n);
    require(rise > tolerance, "A slide between two planes needs a direction that crosses them");
    const SlideExtent extent = slide_extent(solid, origin, n);
    const ShadowPlane plane = plane_across(origin + n * from, n);

    if (extent.height.most > from + tolerance || extent.height.least + rise < to - tolerance)
        return slide_cut(
            solid,
            direction,
            plane,
            n,
            to - from,
            extent.box,
            tolerance
        );

    std::vector<int> leading;
    const BRep piece = split_along_contact_impl(
        solid,
        Steady{d},
        leading,
        tolerance,
        nullptr
    );
    const Xform flat = projection_along(d, plane.base, n);
    Shadow shadow{plane, extent.box.size(), tolerance};

    for (const BRepRef& r : leading_rim(piece, leading))
        shadow.add_cast(piece.edge_curve(r.index), r.orientation == F, flat);

    shadow.cross_all();
    shadow.find_arcs();
    shadow.join_loops();
    const BRep swept = shadow.room(direction * ((to - from) / rise));
    brep_make::checked(swept, "What the solid sweeps between the planes");

    return swept;
}

}
}

BRep split_along_contact(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    std::vector<int>& leading,
    double tolerance,
    bool* sinks
) {
    return char_detail::split_along_contact_impl(
        solid,
        velocity,
        leading,
        tolerance,
        sinks
    );
}

bool curved_contact(const BRep& solid, const std::function<Vector(const Point&)>& velocity) {
    return char_detail::curved_contact_impl(solid, velocity);
}

BRep through_contact(
    const BRep& solid,
    const std::function<Vector(const Point&)>& velocity,
    const std::function<BRep(const BRep&, double)>& sweep,
    double extent,
    double tolerance,
    int spans
) {
    return char_detail::through_contact_impl(
        solid,
        velocity,
        sweep,
        extent,
        tolerance,
        spans
    );
}

BRep screw_within(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double pitch,
    double angle,
    double reach,
    double tolerance
) {
    return char_detail::screw_within_impl(
        solid,
        origin,
        axis,
        pitch,
        angle,
        reach,
        tolerance
    );
}

BRep turn_within(
    const BRep& solid,
    const Point& origin,
    const Vector& axis,
    double angle,
    double least,
    double most,
    double tolerance
) {
    return char_detail::turn_within_impl(
        solid,
        origin,
        axis,
        angle,
        least,
        most,
        tolerance
    );
}

BRep slide_within(
    const BRep& solid,
    const Vector& direction,
    const Point& origin,
    const Vector& normal,
    double from,
    double to,
    double tolerance
) {
    return char_detail::slide_within_impl(
        solid,
        direction,
        origin,
        normal,
        from,
        to,
        tolerance
    );
}

}
