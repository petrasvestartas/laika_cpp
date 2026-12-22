#include "brep_near.h"
#include "bop.h"
#include "brep_check.h"
#include "brep_classify.h"
#include "brep_edge_frame.h"
#include "brep_fillet.h"
#include "brep_make.h"
#include "brep_sew.h"
#include "brep_sweep.h"
#include "brep_thicken.h"
#include "brep_tweak.h"
#include "primitives.h"
#include "xform.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace laika_cpp::brep_near {

namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Basics
// ═══════════════════════════════════════════════════════════════════════════

constexpr double pi = std::numbers::pi;
constexpr double tau = 2.0 * std::numbers::pi;
constexpr BRepOrientation forward = BRepOrientation::Forward;
constexpr BRepOrientation backward = BRepOrientation::Reversed;

/// Throw a reason where a condition fails.
void require(bool ok, std::string_view why) {
    if (!ok)
        throw std::runtime_error(std::string(why));
}

/// Remainder of a division, never negative.
double rem_euclid(double a, double m) {

    const double r = std::fmod(a, m);

    if (r < 0.0)
        return r + m;

    return r;
}

/// One with the sign of a value, one at zero.
double sign_of(double value) {

    if (value >= 0.0)
        return 1.0;

    return -1.0;
}

/// A point or a vector in a plane.
struct Vec2 {
    double x = 0.0; // First coordinate.
    double y = 0.0; // Second coordinate.

    Vec2 operator+(const Vec2& o) const {
        return {x + o.x, y + o.y};
    }

    Vec2 operator-(const Vec2& o) const {
        return {x - o.x, y - o.y};
    }

    Vec2 operator*(double s) const {
        return {x * s, y * s};
    }

    /// Scalar product.
    double dot(const Vec2& o) const {
        return x * o.x + y * o.y;
    }

    /// Signed area of the two vectors' parallelogram.
    double cross(const Vec2& o) const {
        return x * o.y - y * o.x;
    }

    /// Length.
    double norm() const {
        return std::hypot(x, y);
    }

    /// Distance to another point.
    double dist(const Vec2& o) const {
        return std::hypot(x - o.x, y - o.y);
    }

    /// The vector turned a quarter to the left.
    Vec2 perp() const {
        return {-y, x};
    }
};

/// The point at an angle of the circle about a centre.
Vec2 polar(const Vec2& centre, double radius, double angle) {
    return {centre.x + radius * std::cos(angle), centre.y + radius * std::sin(angle)};
}

/// Angle of a point seen from a centre.
double angle_about(const Vec2& centre, const Vec2& p) {
    return std::atan2(p.y - centre.y, p.x - centre.x);
}

/// The way from an axis square out to a point.
Vector off_axis(const Point& p, const Point& origin, const Vector& axis) {
    return (p - origin) - axis * (p - origin).dot(axis);
}

/// A unit vector square to a direction.
Vector square_to(const Vector& dir) {

    Vector ref;

    if (std::abs(dir[0]) < 0.9)
        ref = Vector(1, 0, 0);
    else
        ref = Vector(0, 1, 0);

    return (ref - dir * ref.dot(dir)).normalized();
}

/// The same vector without its remembered length, so that it is measured again.
Vector remeasured(const Vector& v) {
    return Vector(v[0], v[1], v[2]);
}

/// A plane's origin and its two axes.
struct Frame2 {
    Point o; // Origin.
    Vector x; // First axis.
    Vector y; // Second axis.

    /// Coordinates of a point.
    Vec2 point(const Point& p) const {

        const Vector q = p - o;

        return {q.dot(x), q.dot(y)};
    }

    /// Coordinates of a vector.
    Vec2 vector(const Vector& v) const {
        return {v.dot(x), v.dot(y)};
    }

    /// The point with these coordinates.
    Point lift(const Vec2& q) const {
        return o + x * q.x + y * q.y;
    }
};

/// Whether a surface turns about an axis: a cylinder, cone, sphere or torus.
bool turns(const Surface& s) {

    const Surface::Kind kind = s.kind();

    return kind == Surface::Kind::Cylinder || kind == Surface::Kind::Cone ||
        kind == Surface::Kind::Sphere || kind == Surface::Kind::Torus;
}

/// Whether two directions lie along one line.
bool along_one_line(const Vector& a, const Vector& b) {
    return a.cross(b).magnitude() <= 1e-6;
}

/// Whether a point lies near an axis.
bool on_axis(
    const Point& p,
    const Point& origin,
    const Vector& axis,
    double reach
) {
    return (p - origin).cross(axis).magnitude() <= reach;
}

/// The result of a boolean operation; throws where it fails.
BRep bop_op(const BRep& a, const BRep& b, bop::Operation op) {

    bop::Report report;
    BRep out = bop::apply(
        a,
        b,
        op,
        0.0,
        &report
    );
    require(report.failure.empty(), "Boolean operation failed: " + report.failure);

    return out;
}

/// Whether a result is a solid with faces.
bool is_body(const BRep& b) {
    return b.face_count() > 0 && b.is_solid();
}

/// Copy the name and the display attributes of a model.
void copy_meta(const BRep& src, BRep& dst) {

    dst.name = src.name;
    dst.surfacecolor = src.surfacecolor;
    dst.is_visible = src.is_visible;
    dst.is_locked = src.is_locked;
    dst.width = src.width;
}

/// The result with the source's name and display attributes.
BRep with_meta(const BRep& src, BRep res) {

    copy_meta(src, res);

    return res;
}

/// The result with the source's attributes; throws a reason where it is no solid.
BRep solid_with_meta(const BRep& src, BRep res, std::string_view why) {

    require(is_body(res), why);
    copy_meta(src, res);

    return res;
}

// ═══════════════════════════════════════════════════════════════════════════
// Boxes and unions
// ═══════════════════════════════════════════════════════════════════════════
/// A box along the axes, empty until a point is added.
struct Box3 {
    Point lo{1e300, 1e300, 1e300}; // Least corner.
    Point hi{-1e300, -1e300, -1e300}; // Greatest corner.

    /// Grow the box to hold a point.
    void add(const Point& p) {
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], p[d]);
            hi[d] = std::max(hi[d], p[d]);
        }
    }
};

/// A box about the vertices and the surfaces of a model.
Box3 brep_box(const BRep& b) {

    Box3 box;

    for (const BRepVertex& v : b.m_vertices)
        box.add(v.point);

    for (const Surface& s : b.m_surfaces) {
        const AABB sb = s.aabb();
        box.add(sb.min_point());
        box.add(sb.max_point());
    }

    return box;
}

/// Whether two boxes meet or nearly do.
bool boxes_overlap(const Box3& a, const Box3& b) {

    const double pad = 1e-5;

    for (int d = 0; d < 3; ++d)
        if (a.hi[d] + pad < b.lo[d] || b.hi[d] + pad < a.lo[d])
            return false;

    return true;
}

/// The box about two boxes.
Box3 merge_box(const Box3& a, const Box3& b) {

    Box3 out = a;
    out.add(b.lo);
    out.add(b.hi);

    return out;
}

/// Whether no two boxes meet.
bool all_apart(const std::vector<Box3>& boxes) {

    for (size_t i = 0; i < boxes.size(); ++i)
        for (size_t j = i + 1; j < boxes.size(); ++j)
            if (boxes_overlap(boxes[i], boxes[j]))
                return false;

    return true;
}

/// The next unused part to unite with one: any where all lie apart, else one that reaches it.
size_t partner_of(
    size_t i,
    const std::vector<Box3>& boxes,
    const std::vector<bool>& used,
    bool apart
) {

    for (size_t j = i + 1; j < boxes.size(); ++j)
        if (!used[j] && (apart || boxes_overlap(boxes[i], boxes[j])))
            return j;

    return boxes.size();
}

/// Unite the parts two by two.
void unite_pairs(std::vector<BRep>& parts, std::vector<Box3>& boxes) {

    const bool apart = all_apart(boxes);
    std::vector<BRep> next;
    std::vector<Box3> next_boxes;
    std::vector<bool> used(parts.size(), false);

    for (size_t i = 0; i < parts.size(); ++i) {
        if (used[i])
            continue;

        used[i] = true;
        const size_t partner = partner_of(
            i,
            boxes,
            used,
            apart
        );

        if (partner < parts.size()) {
            used[partner] = true;
            next.push_back(bop_op(parts[i], parts[partner], bop::Operation::Union));
            next_boxes.push_back(merge_box(boxes[i], boxes[partner]));
        } else {
            next.push_back(std::move(parts[i]));
            next_boxes.push_back(boxes[i]);
        }
    }

    parts = std::move(next);
    boxes = std::move(next_boxes);
}

/// Whether a part has no faces.
bool is_empty(const BRep& part) {
    return part.face_count() == 0;
}

/// The union of all parts that have faces.
BRep union_all(std::vector<BRep> parts) {

    std::erase_if(parts, is_empty);
    require(!parts.empty(), "No solid parts to unite");
    std::vector<Box3> boxes;

    for (const BRep& p : parts)
        boxes.push_back(brep_box(p));

    while (parts.size() > 1)
        unite_pairs(parts, boxes);

    return std::move(parts[0]);
}

// ═══════════════════════════════════════════════════════════════════════════
// Curves and surfaces read as analytic
// ═══════════════════════════════════════════════════════════════════════════
/// The curve of an edge, analytic where its spline is one.
Curve recognized_edge_curve(const BRep& b, int edge) {

    const Curve raw = b.edge_curve(edge);

    if (raw.kind() != Curve::Kind::Nurbs)
        return raw;

    return Curve::recognized(raw.nurbs(), 1e-10);
}

/// The surface of a face, as it is stored.
const Surface& stored_surface(const BRep& b, int face) {
    return b.m_surfaces[b.m_faces[face].surface_index];
}

/// The surface of a face, analytic where its spline is one.
Surface recognized_face_surface(const BRep& b, int face) {

    const Surface& raw = stored_surface(b, face);

    if (raw.kind() != Surface::Kind::Nurbs)
        return raw;

    const Surface rec = Surface::recognized(raw.nurbs(), 1e-9);

    if (rec.kind() == Surface::Kind::Nurbs)
        return raw;

    return rec;
}

/// Whether an edge has no curve of its own.
bool is_pole(const BRepEdge& edge) {
    return edge.degenerated || edge.curve_3d_index < 0;
}

/// The uses of edges in all the wires of a face.
std::vector<BRepRef> face_uses(const BRep& b, int face) {

    std::vector<BRepRef> uses;

    for (const BRepRef& w : b.m_faces[face].wires)
        for (const BRepRef& u : b.m_wires[w.index].edges)
            uses.push_back(u);

    return uses;
}

/// How often a face uses each of its edges.
std::map<int, int> use_counts(const BRep& b, int face) {

    std::map<int, int> counts;

    for (const BRepRef& u : face_uses(b, face))
        ++counts[u.index];

    return counts;
}

/// Whether two faces only meet at an edge.
bool joins_two_faces(const std::vector<BRepRef>& faces) {
    return faces.size() == 2 && faces[0].index != faces[1].index;
}

/// The face on the other side of an edge.
int face_beside(const std::vector<BRepRef>& faces, int face) {

    if (faces[0].index == face)
        return faces[1].index;

    return faces[0].index;
}

// ═══════════════════════════════════════════════════════════════════════════
// A point within a face
// ═══════════════════════════════════════════════════════════════════════════
/// A point within a face and the way out of the solid there.
struct Sample {
    Point at; // The point.
    Vector out; // The unit normal out.
};

/// The outline of a face in its parameters, as segments.
struct UvOutline {
    std::vector<std::pair<Point, Point>> segments; // The segments.
    std::array<double, 2> lo{1e300, 1e300}; // Least parameters.
    std::array<double, 2> hi{-1e300, -1e300}; // Greatest parameters.

    /// Take in a point of the outline.
    void widen(const Point& uv) {
        for (int d = 0; d < 2; ++d) {
            lo[d] = std::min(lo[d], uv[d]);
            hi[d] = std::max(hi[d], uv[d]);
        }
    }

    /// Whether the outline encloses anything.
    bool encloses() const {
        return !segments.empty() && hi[0] > lo[0] && hi[1] > lo[1];
    }

    /// Where the outline crosses a line of constant parameter, in order.
    std::vector<double> crossings(int axis, double cut) const {

        const int other = 1 - axis;
        std::vector<double> hits;

        for (const std::pair<Point, Point>& s : segments) {
            const Point& p0 = s.first;
            const Point& p1 = s.second;

            if ((p0[axis] <= cut && p1[axis] > cut) || (p1[axis] <= cut && p0[axis] > cut))
                hits.push_back(
                    p0[other] + (p1[other] - p0[other]) * (cut - p0[axis]) / (p1[axis] - p0[axis])
                );
        }

        std::sort(hits.begin(), hits.end());

        return hits;
    }
};

/// The pcurve of an edge on a surface, or none.
const BRepCurveOnSurface* pcurve_on(const BRepEdge& edge, int surface) {

    for (const BRepCurveOnSurface& p : edge.pcurves)
        if (p.surface_index == surface)
            return &p;

    return nullptr;
}

/// Add points along an edge's use to the outline of its face; false where it has no pcurve.
bool trace_use(
    const BRep& b,
    int surface,
    const BRepRef& use,
    UvOutline& outline,
    std::vector<Point>& poly
) {

    const BRepCurveOnSurface* pc = pcurve_on(b.m_edges[use.index], surface);

    if (!pc)
        return false;

    const bool rev = use.orientation == backward;
    const int curve = pc->index_for(use.orientation);

    if (curve < 0)
        return false;

    const std::pair<double, double> s = b.pcurve_range(*pc, pc->use_second(use.orientation));

    if (!(s.second > s.first))
        return false;

    const Curve2d& c2 = b.m_curves_2d[curve];
    int count;

    if (c2.kind() == Curve::Kind::Line)
        count = 1;
    else
        count = 16;

    for (int k = 0; k < count; ++k) {
        double t;

        if (rev)
            t = s.second - (s.second - s.first) * k / count;
        else
            t = s.first + (s.second - s.first) * k / count;

        const Point uv = c2.point_at(t);
        outline.widen(uv);
        poly.push_back(uv);
    }

    return true;
}

/// Trace the wires of a face in its parameters; false where one cannot be.
bool trace_face(const BRep& b, const BRepFace& face, UvOutline& outline) {

    for (const BRepRef& w : face.wires) {
        std::vector<Point> poly;

        for (const BRepRef& r : b.wire_edges(w)) {
            if (r.orientation == BRepOrientation::Internal ||
                r.orientation == BRepOrientation::External)
                continue;

            if (!trace_use(
                b,
                face.surface_index,
                r,
                outline,
                poly
            ))
                return false;
        }

        for (size_t i = 0; poly.size() >= 2 && i < poly.size(); ++i)
            outline.segments.push_back({poly[i], poly[(i + 1) % poly.size()]});
    }

    return outline.encloses();
}

/// The middle of the widest stretch within an outline along a line of constant parameter.
std::optional<Vec2> widest_middle(const UvOutline& outline, int axis, double fraction) {

    const double cut = outline.lo[axis] + fraction * (outline.hi[axis] - outline.lo[axis]);
    const std::vector<double> hits = outline.crossings(axis, cut);

    if (hits.size() < 2 || hits.size() % 2 != 0)
        return {};

    size_t best = 0;
    double width = -1.0;

    for (size_t k = 0; k + 1 < hits.size(); k += 2)
        if (hits[k + 1] - hits[k] > width) {
            width = hits[k + 1] - hits[k];
            best = k;
        }

    if (!(width > 1e-12))
        return {};

    const double mid = 0.5 * (hits[best] + hits[best + 1]);

    if (axis == 1)
        return Vec2{mid, cut};

    return Vec2{cut, mid};
}

/// A point within the traced outline of a face where the normal is known.
std::optional<Sample> outline_sample(const UvOutline& outline, const Surface& s, double outward) {

    for (int axis : {1, 0})
        for (double fraction : {0.5137, 0.3179, 0.7193, 0.2131, 0.8173}) {
            const std::optional<Vec2> uv = widest_middle(outline, axis, fraction);

            if (!uv)
                continue;

            const Vector n = s.normal_at(uv->x, uv->y) * outward;

            if (n.magnitude() > 0.5)
                return Sample{s.point_at(uv->x, uv->y), n};
        }

    return {};
}

/// The point of a face nearest the middle of its largest triangle.
std::optional<Sample> mesh_sample(
    const BRep& b,
    int face,
    const Surface& s,
    double outward
) {

    const std::vector<Mesh> meshes = b.face_meshes();

    if (face >= static_cast<int>(meshes.size()))
        return {};

    const std::pair<std::vector<Point>, std::vector<std::vector<size_t>>> mesh =
        meshes[face].to_vertices_and_faces();
    const std::vector<Point>& pts = mesh.first;
    double largest = -1.0;
    Point middle;

    for (const std::vector<size_t>& tri : mesh.second) {
        if (tri.size() < 3)
            continue;

        const Vector ab = pts[tri[1]] - pts[tri[0]];
        const Vector ac = pts[tri[2]] - pts[tri[0]];
        const double area = ab.cross(ac).magnitude();

        if (area > largest) {
            largest = area;
            middle = pts[tri[0]] + (ab + ac) * (1.0 / 3.0);
        }
    }

    if (largest <= 0.0)
        return {};

    const std::pair<double, double> uv = s.closest_parameters(middle);
    const Sample sample{
        s.point_at(uv.first, uv.second),
        s.normal_at(uv.first, uv.second) * outward
    };

    if (!(sample.out.magnitude() > 0.5))
        return {};

    return sample;
}

/// One where a face looks out along its surface's normal, else minus one.
double facing(const BRep& b, int face) {

    if (b.face_orientation(face) == forward)
        return 1.0;

    return -1.0;
}

/// A point within a face and the way out there, or none.
std::optional<Sample> face_sample(const BRep& b, int face) {

    if (face < 0 || face >= b.face_count())
        return {};

    const BRepFace& bf = b.m_faces[face];
    const Surface& s = b.m_surfaces[bf.surface_index];
    const double outward = facing(b, face);
    UvOutline outline;

    if (!bf.wires.empty() && trace_face(b, bf, outline)) {
        const std::optional<Sample> sample = outline_sample(outline, s, outward);

        if (sample)
            return sample;
    }

    return mesh_sample(
        b,
        face,
        s,
        outward
    );
}

/// A point within a face and the way out there; throws a reason where there is none.
Sample need_sample(const BRep& b, int face, std::string_view why) {

    const std::optional<Sample> sample = face_sample(b, face);
    require(sample.has_value(), why);

    return *sample;
}

/// The way out of the solid at the point of a face nearest to a given one.
Vector face_outward_at(const BRep& b, int face, const Point& p) {

    const Surface& s = stored_surface(b, face);
    const std::pair<double, double> uv = brep_edge_frame::foot(s, p);

    return s.normal_at(uv.first, uv.second) * facing(b, face);
}

// ═══════════════════════════════════════════════════════════════════════════
// Creases and corners
// ═══════════════════════════════════════════════════════════════════════════
/// The edges where two faces meet at an angle.
struct Creases {
    std::vector<int> convex; // Those that stand out.
    std::vector<int> concave; // Those that go in.
};

/// The creases of a model, told apart at their middles.
Creases creases_of(const BRep& b) {

    Creases found;

    for (int e = 0; e < b.edge_count(); ++e) {
        if (is_pole(b.m_edges[e]) || !joins_two_faces(b.edge_faces(e)))
            continue;

        const brep_edge_frame::Spine sp = brep_edge_frame::spine(b, e);
        const std::pair<double, double> t = sp.curve.domain();
        const brep_edge_frame::Station st = brep_edge_frame::station(
            sp,
            0.5 * (t.first + t.second)
        );
        const double bend = st.g[1].dot(st.n[0]);

        if (bend < -1e-6)
            found.convex.push_back(e);
        else if (bend > 1e-6)
            found.concave.push_back(e);
    }

    return found;
}

/// Whether a face lies on a cone and looks away from its axis.
bool cone_convex_apex(const BRep& b, int face) {

    const Surface s = recognized_face_surface(b, face);

    if (s.kind() != Surface::Kind::Cone)
        return false;

    const std::optional<Sample> sample = face_sample(b, face);

    return sample && sample->out.dot(off_axis(sample->at, s.origin(), s.z())) > 0.0;
}

/// Whether a face lies on a cone and looks at its axis.
bool cone_concave_apex(const BRep& b, int face) {
    return recognized_face_surface(b, face).kind() == Surface::Kind::Cone &&
        !cone_convex_apex(b, face);
}

/// The directions in which the edges leave each of their vertices.
std::map<int, std::vector<Vector>> leaving_directions(
    const BRep& b,
    const std::vector<int>& edges
) {

    std::map<int, std::vector<Vector>> leaving;

    for (int e : edges) {
        const BRepEdge& edge = b.m_edges[e];

        if (is_pole(edge))
            continue;

        const Curve c = b.edge_curve(e);
        const std::pair<double, double> t = c.domain();
        leaving[edge.start_vertex].push_back(c.evaluate(t.first, 1)[1].normalized());
        leaving[edge.end_vertex].push_back(c.evaluate(t.second, 1)[1].normalized() * -1.0);
    }

    return leaving;
}

/// Whether two directions at a vertex belong to edges that run on into one another.
bool runs_on(const std::vector<Vector>& dirs) {
    return dirs.size() == 2 && dirs[0].dot(dirs[1]) <= -1.0 + 1e-5;
}

/// The vertices where the edges end or turn.
std::set<int> bent_vertices(const BRep& b, const std::vector<int>& edges) {

    std::set<int> bent;

    for (const std::pair<const int, std::vector<Vector>>& at : leaving_directions(b, edges))
        if (!runs_on(at.second))
            bent.insert(at.first);

    return bent;
}

/// Add the poles of a face.
void add_poles(const BRep& b, int face, std::set<int>& vertices) {
    for (const BRepRef& u : face_uses(b, face))
        if (b.m_edges[u.index].degenerated)
            vertices.insert(b.m_edges[u.index].start_vertex);
}

/// The vertices where convex edges end or turn and the tips of convex cones.
std::set<int> convex_corners(const BRep& b, const std::vector<int>& edges) {

    std::set<int> corners = bent_vertices(b, edges);

    for (int f = 0; f < b.face_count(); ++f)
        if (cone_convex_apex(b, f))
            add_poles(b, f, corners);

    return corners;
}

/// The vertices where concave edges end or turn and the tips of concave cones not left open.
std::set<int> concave_corners(
    const BRep& b,
    const std::vector<int>& edges,
    const std::set<int>& open
) {

    std::set<int> corners = bent_vertices(b, edges);

    for (int f = 0; f < b.face_count(); ++f)
        if (!open.count(f) && cone_concave_apex(b, f))
            add_poles(b, f, corners);

    return corners;
}

// ═══════════════════════════════════════════════════════════════════════════
// Simple solids
// ═══════════════════════════════════════════════════════════════════════════
/// Turn a solid that stands along z to stand along a unit direction.
void stand_along(BRep& b, const Vector& z) {
    if (z[2] < -1.0 + 1e-15)
        b.transform(Xform::rotation_x(pi));
    else if (z[2] < 1.0 - 1e-15)
        b.transform(
            Xform::rotation(
                Vector(-z[1], z[0], 0.0).normalized(),
                std::acos(std::clamp(z[2], -1.0, 1.0))
            )
        );
}

/// Move a solid by the way from the origin to a point.
void carry_to(BRep& b, const Point& p) {
    b.transform(Xform::translation(p[0], p[1], p[2]));
}

/// A ball whose poles lie off every axis, so that flat and cylindrical cuts rarely meet them.
BRep ball_at(const Point& center, double radius) {

    BRep s = BRep::create_sphere(radius);
    const Vector axis = Vector(0.23145502494, 0.37139067635, 0.89910885732).normalized();
    const Vector turn = Vector(0, 0, 1).cross(axis).normalized();
    s.transform(Xform::rotation(turn, std::acos(std::clamp(axis[2], -1.0, 1.0))));
    carry_to(s, center);

    return s;
}

/// A cylinder from a point along a direction.
BRep make_cylinder_along(
    const Point& p0,
    const Vector& dir,
    double length,
    double radius
) {

    BRep c = BRep::create_cylinder(radius, length);
    stand_along(c, dir.normalized());
    carry_to(c, p0);

    return c;
}

/// A cube that stands for the half space on one side of a plane.
BRep halfspace_box(const Point& on, const Vector& keep_dir, double reach) {

    const Vector z = keep_dir.normalized();
    BRep b = BRep::create_box(2.0 * reach, 2.0 * reach, 2.0 * reach);
    stand_along(b, z);
    carry_to(b, on + z * reach);

    return b;
}

/// The solid a loop of curves sweeps about an axis.
BRep turned(
    const std::vector<Curve>& loop,
    const Point& origin,
    const Vector& axis,
    double angle,
    double tolerance
) {
    return brep_sweep::revolve(
        brep_sweep::face(loop, {}, tolerance),
        origin,
        axis,
        angle,
        tolerance
    );
}

/// What a disc sweeps about an axis it touches or crosses: a horn or a spindle torus.
BRep closed_torus(
    const Frame2& meridian,
    double major,
    double minor,
    double angle,
    double tolerance
) {

    std::vector<Curve> loop;

    if (std::abs(minor - major) <= 10.0 * tolerance) {
        const Point pole = meridian.lift({0.0, 0.0});
        const Point rim = meridian.lift({2.0 * major, 0.0});
        loop.push_back(brep_sweep::arc(pole, meridian.lift({major, -major}), rim));
        loop.push_back(brep_sweep::arc(rim, meridian.lift({major, major}), pole));
    } else {
        const double h = std::sqrt(minor * minor - major * major);
        const Point low = meridian.lift({0.0, -h});
        const Point high = meridian.lift({0.0, h});
        loop.push_back(brep_sweep::arc(low, meridian.lift({major + minor, 0.0}), high));
        loop.push_back(Curve::line(high, low));
    }

    return turned(
        loop,
        meridian.o,
        meridian.y,
        angle,
        tolerance
    );
}

/// The solid within a torus that has no hole, moved out by a distance.
BRep torus_parallel_solid(const Surface& torus, double distance, double tolerance) {

    const double minor = torus.minor() + distance;
    require(minor >= torus.radius() - 10.0 * tolerance, "Not a horn or spindle torus");
    const Frame2 meridian{torus.origin(), torus.x().normalized(), torus.z().normalized()};

    return closed_torus(
        meridian,
        torus.radius(),
        minor,
        tau,
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Plane curves and their parallels
// ═══════════════════════════════════════════════════════════════════════════
/// Keep the first of sorted values that lie within a gap of one another.
void drop_repeats(std::vector<double>& values, double gap) {

    std::vector<double> kept;

    for (double v : values)
        if (kept.empty() || !(std::abs(kept.back() - v) <= gap))
            kept.push_back(v);

    values = kept;
}

/// A point of a plane curve with two derivatives.
struct Jet2 {
    Vec2 p; // The point.
    Vec2 d; // First derivative.
    Vec2 dd; // Second derivative.
};

/// A part of a curve seen in a plane.
struct Stretch2D {
    Curve curve; // The curve.
    Frame2 frame; // The plane.
    double start = 0.0; // First parameter.
    double end = 1.0; // Last parameter.
    bool closed = false; // Whether it closes on itself.
    std::vector<double> breaks = {}; // Parameters where its spans meet.

    /// Length in parameter.
    double span() const {
        return end - start;
    }

    /// The same parameter within the first turn of a closed curve.
    double wrap(double u) const {

        if (closed)
            return start + rem_euclid(u - start, span());

        return u;
    }

    /// Distance of two parameters, the shorter way round on a closed curve.
    double apart(double a, double b) const {

        if (!closed)
            return std::abs(a - b);

        const double r = rem_euclid(a - b, span());

        return std::min(r, span() - r);
    }

    /// The point and its derivatives at a parameter.
    Jet2 at(double u) const {

        const std::vector<Vector> dv = curve.evaluate(wrap(u), 2);

        return {
            frame.point(Point(dv[0][0], dv[0][1], dv[0][2])),
            frame.vector(dv[1]),
            frame.vector(dv[2])
        };
    }

    /// Curvature towards a side.
    double bend(double u, double side) const {

        const Jet2 j = at(u);
        const Vec2 n = j.d.perp() * (side / std::max(j.d.norm(), 1e-300));

        return n.dot(j.dd) / std::max(j.d.dot(j.d), 1e-300);
    }

    /// Parameters at even steps, at the breaks and at some more, in order.
    std::vector<double> samples(int n, const std::vector<double>& extra = {}) const {

        const double step = span() / n;
        int last;

        if (closed)
            last = n - 1;
        else
            last = n;

        std::vector<double> us;

        for (int i = 0; i <= last; ++i)
            us.push_back(start + step * i);

        for (double b : breaks)
            if (b > start && b < end)
                us.push_back(b);

        for (double b : extra)
            if (b > start && b < end)
                us.push_back(b);

        std::sort(us.begin(), us.end());
        drop_repeats(us, 1e-14 * span());

        return us;
    }

    /// The parameter of the nearest point, from a start between two bounds.
    double nearest(
        const Vec2& p,
        double u,
        double lo,
        double hi
    ) const {

        for (int it = 0; it < 40; ++it) {
            const Jet2 j = at(u);
            const double g = (j.p - p).dot(j.d);
            const double dg = j.d.dot(j.d) + (j.p - p).dot(j.dd);

            if (dg <= 0.0)
                break;

            const double next = std::clamp(u - g / dg, lo, hi);
            const bool settled = std::abs(next - u) <= 1e-15 * span();
            u = next;

            if (settled)
                break;
        }

        return u;
    }

    /// Distance of a point.
    double distance(const Vec2& p) const {

        const std::vector<double> us = samples(2048);
        double best = std::numeric_limits<double>::infinity();
        size_t idx = 0;

        for (size_t i = 0; i < us.size(); ++i) {
            const double dist = at(us[i]).p.dist(p);

            if (dist < best) {
                best = dist;
                idx = i;
            }
        }

        double step;

        if (closed)
            step = span() / 2048.0;
        else
            step = 0.0;

        double lo;

        if (idx > 0)
            lo = us[idx - 1];
        else
            lo = us[idx] - step;

        double hi;

        if (idx + 1 < us.size())
            hi = us[idx + 1];
        else
            hi = us[idx] + step;

        return std::min(
            best,
            at(nearest(
                p,
                us[idx],
                lo,
                hi
            ))
                .p.dist(p)
        );
    }
};

/// A stretch of a curve's parameter.
struct Range {
    double from; // First parameter.
    double to; // Last parameter.
};

/// The curve at a distance to one side of a plane curve.
struct Parallel {
    const Stretch2D& curve; // The curve.
    double side; // One to the left, minus one to the right.
    double d; // The distance.

    /// The parallel's point at a parameter of the curve.
    Vec2 at(double u) const {

        const Jet2 j = curve.at(u);

        return j.p + j.d.perp() * (side / std::max(j.d.norm(), 1e-300)) * d;
    }

    /// The parallel's derivative at a parameter of the curve.
    Vec2 slope(double u) const {

        const Jet2 j = curve.at(u);
        const Vec2 n = j.d.perp() * (side / std::max(j.d.norm(), 1e-300));
        const double k = n.dot(j.dd) / std::max(j.d.dot(j.d), 1e-300);

        return j.d * (1.0 - d * k);
    }

    /// Above zero where the parallel runs back against the curve.
    double fold(double u) const {
        return d * curve.bend(u, side) - 1.0;
    }

    /// Where the fold changes sign between two parameters.
    double fold_root(double lo, double hi) const {

        const bool up = fold(lo) <= 0.0;

        for (int it = 0; it < 120; ++it) {
            const double mid = 0.5 * (lo + hi);

            if (mid <= lo || mid >= hi)
                break;

            if ((fold(mid) <= 0.0) == up)
                lo = mid;
            else
                hi = mid;
        }

        return 0.5 * (lo + hi);
    }

    /// Where the fold is greatest between two parameters, or least for the sign minus one.
    double fold_peak(double lo, double hi, double sign) const {

        const double gr = 0.5 * (std::sqrt(5.0) - 1.0);
        double x1 = hi - gr * (hi - lo);
        double x2 = lo + gr * (hi - lo);
        double f1 = sign * fold(x1);
        double f2 = sign * fold(x2);

        for (int it = 0; it < 80 && hi - lo > 1e-15 * curve.span(); ++it) {
            if (f1 > f2) {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - gr * (hi - lo);
                f1 = sign * fold(x1);
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + gr * (hi - lo);
                f2 = sign * fold(x2);
            }
        }

        return 0.5 * (lo + hi);
    }

    /// Add the two roots beside a sample where the fold peaks across zero between its neighbours.
    void add_hidden(
        const std::vector<double>& us,
        const std::vector<double>& gs,
        size_t i,
        std::vector<double>& out
    ) const {

        size_t m;

        if (curve.closed)
            m = us.size() - 1;
        else
            m = us.size();

        if (!curve.closed && (i == 0 || i + 1 >= m))
            return;

        const size_t prev = (i + m - 1) % m;
        const size_t next = (i + 1) % m;
        const double a = gs[prev];
        const double b = gs[i];
        const double c = gs[next];
        const bool peak = b >= a && b >= c && b <= 0.0;
        const bool dip = b <= a && b <= c && b > 0.0;

        if (!peak && !dip)
            return;

        double lo;

        if (curve.closed)
            lo = us[i] - rem_euclid(us[i] - us[prev], curve.span());
        else
            lo = us[prev];

        double hi;

        if (curve.closed)
            hi = us[i] + rem_euclid(us[next] - us[i], curve.span());
        else
            hi = us[next];

        double sign;

        if (peak)
            sign = 1.0;
        else
            sign = -1.0;

        const double mid = fold_peak(lo, hi, sign);

        if ((fold(mid) <= 0.0) != (b <= 0.0)) {
            out.push_back(fold_root(lo, mid));
            out.push_back(fold_root(mid, hi));
        }
    }

    /// The parameters where the parallel turns back, in order.
    std::vector<double> cusps() const {

        std::vector<double> us = curve.samples(512);

        if (curve.closed)
            us.push_back(curve.end);

        std::vector<double> gs;

        for (double u : us)
            gs.push_back(fold(u));

        std::vector<double> out;

        for (size_t i = 0; i + 1 < us.size(); ++i)
            if ((gs[i] <= 0.0) != (gs[i + 1] <= 0.0))
                out.push_back(fold_root(us[i], us[i + 1]));

        size_t m;

        if (curve.closed)
            m = us.size() - 1;
        else
            m = us.size();

        for (size_t i = 0; i < m; ++i)
            add_hidden(
                us,
                gs,
                i,
                out
            );

        for (double& u : out)
            u = curve.wrap(u);

        std::sort(out.begin(), out.end());
        drop_repeats(out, 1e-12 * curve.span());

        return out;
    }

    /// Bring a pair of parameters to where the parallel crosses itself; none where it does not.
    std::optional<Range> crossing(double a, double b) const {

        bool converged = false;

        for (int it = 0; it < 60 && !converged; ++it) {
            const Vec2 f = at(a) - at(b);
            converged = f.norm() <= 1e-13 * (1.0 + d);
            const Vec2 da = slope(a);
            const Vec2 db = slope(b);
            const double det = db.cross(da);

            if (converged || std::abs(det) <= 1e-300)
                break;

            a += f.cross(db) / det;
            b += f.cross(da) / det;

            if (!std::isfinite(a) || !std::isfinite(b))
                return {};
        }

        if (!converged && at(a).dist(at(b)) > 1e-8 * (1.0 + d))
            return {};

        if (curve.apart(a, b) <= 1e-9 * curve.span())
            return {};

        if (!curve.closed && (a < curve.start || a > curve.end || b < curve.start || b > curve.end))
            return {};

        if (curve.closed || a < b)
            return Range{a, b};

        return Range{b, a};
    }
};

/// Where two segments cross, as fractions of each.
std::optional<Vec2> segs_cross(
    const Vec2& p0,
    const Vec2& p1,
    const Vec2& q0,
    const Vec2& q1
) {

    const Vec2 dp = p1 - p0;
    const Vec2 dq = q1 - q0;
    const double den = dp.cross(dq);

    if (den == 0.0)
        return {};

    const double sa = (q0 - p0).cross(dq) / den;
    const double sb = (q0 - p0).cross(dp) / den;

    if (!(sa >= 0.0 && sa < 1.0 && sb >= 0.0 && sb < 1.0))
        return {};

    return Vec2{sa, sb};
}

/// A parameter of a curve and the parallel's point there.
struct Station2 {
    double u; // The parameter.
    Vec2 p; // The point.
};

/// Order of segments by their least first coordinates.
struct LowerX {
    const std::vector<double>& low; // Least first coordinate of each.

    bool operator()(size_t a, size_t b) const {
        return low[a] < low[b];
    }
};

/// A parallel cut where it crosses itself and rid of what comes nearer than its distance.
struct TrimmedParallel {
    Parallel line; // The parallel.
    double span; // Length of the curve in parameter.
    std::vector<double> cusps; // Where the parallel turns back.
    std::vector<double> cuts = {}; // Where it crosses itself.

    TrimmedParallel(const Stretch2D& curve, double side, double d)
        : line{curve, side, d},
        span(curve.span()),
        cusps(line.cusps()) {
    }

    /// Take a crossing in, unless it is known.
    void add_cut(double u) {

        u = line.curve.wrap(u);

        for (double c : cuts)
            if (line.curve.apart(c, u) <= 1e-9 * span)
                return;

        cuts.push_back(u);
    }

    /// Points of the parallel at even steps between two parameters.
    std::vector<Station2> row(double from, double to) const {

        std::vector<Station2> out;

        for (int k = 0; k <= 64; ++k) {
            const double u = from + (to - from) * k / 64.0;
            out.push_back({u, line.at(u)});
        }

        return out;
    }

    /// Cut at the first crossing of the parts beside a fold; false where they do not cross.
    bool cut_rows(
        const std::vector<Station2>& left,
        const std::vector<Station2>& right,
        const Range& fold
    ) {

        for (int a = 0; a < 64; ++a)
            for (int b = 0; b < 64; ++b) {
                const std::optional<Vec2> s = segs_cross(
                    left[a].p,
                    left[a + 1].p,
                    right[b].p,
                    right[b + 1].p
                );

                if (!s)
                    continue;

                const double ua = left[a].u + (left[a + 1].u - left[a].u) * s->x;
                const double ub = right[b].u + (right[b + 1].u - right[b].u) * s->y;
                const std::optional<Range> ab = line.crossing(ua, ub);

                if (ab && ab->from < fold.from && ab->to > fold.to) {
                    add_cut(ab->from);
                    add_cut(ab->to);

                    return true;
                }
            }

        return false;
    }

    /// Look for the crossing about a fold in a window that grows until it holds the curve.
    void cut_fold(const Range& fold) {

        const Stretch2D& curve = line.curve;
        double window = 3.0 * (fold.to - fold.from);

        for (int round = 0; round < 2048; ++round) {
            double lo;

            if (curve.closed)
                lo = fold.from - window;
            else
                lo = std::max(curve.start, fold.from - window);

            double hi;

            if (curve.closed)
                hi = fold.to + window;
            else
                hi = std::min(curve.end, fold.to + window);

            const bool hit = cut_rows(row(lo, fold.from), row(fold.to, hi), fold);

            if (hit || hi - lo >= 2.0 * span ||
                (!curve.closed && lo <= curve.start && hi >= curve.end))
                return;

            window *= 2.0;
        }
    }

    /// Cut about every stretch where the parallel runs back.
    void cut_folds() {
        for (size_t i = 0; i < cusps.size(); ++i) {
            const bool last = i + 1 == cusps.size();

            if (last && !line.curve.closed)
                break;

            double next;

            if (last)
                next = cusps[0] + span;
            else
                next = cusps[i + 1];

            const Range fold{cusps[i], next};

            if (fold.to > fold.from && line.fold(0.5 * (fold.from + fold.to)) > 0.0)
                cut_fold(fold);
        }
    }

    /// Cut wherever two segments of the sampled parallel cross.
    void cut_crossings() {

        const std::vector<double> us = line.curve.samples(2048, cusps);
        std::vector<Vec2> pts;

        for (double u : us)
            pts.push_back(line.at(u));

        const size_t n = pts.size();
        size_t count;

        if (line.curve.closed)
            count = n;
        else
            count = n - 1;

        std::vector<size_t> order(count);
        std::vector<double> low(count);
        std::vector<double> high(count);

        for (size_t i = 0; i < count; ++i) {
            order[i] = i;
            low[i] = std::min(pts[i].x, pts[(i + 1) % n].x);
            high[i] = std::max(pts[i].x, pts[(i + 1) % n].x);
        }

        std::sort(order.begin(), order.end(), LowerX{low});
        std::vector<size_t> active;

        for (size_t i : order) {
            std::vector<size_t> near;

            for (size_t j : active)
                if (!(high[j] < low[i]))
                    near.push_back(j);

            for (size_t j : near)
                if ((i + 1) % n != j && (j + 1) % n != i)
                    cut_pair(
                        us,
                        pts,
                        i,
                        j
                    );

            near.push_back(i);
            active = near;
        }
    }

    /// Cut where two segments of the sampled parallel cross.
    void cut_pair(
        const std::vector<double>& us,
        const std::vector<Vec2>& pts,
        size_t i,
        size_t j
    ) {

        const size_t n = pts.size();
        const std::optional<Vec2> s = segs_cross(
            pts[i],
            pts[(i + 1) % n],
            pts[j],
            pts[(j + 1) % n]
        );

        if (!s)
            return;

        double next_i;

        if (i + 1 < n)
            next_i = us[i + 1];
        else
            next_i = us[0] + span;

        double next_j;

        if (j + 1 < n)
            next_j = us[j + 1];
        else
            next_j = us[0] + span;

        const std::optional<Range> ab = line.crossing(
            us[i] + (next_i - us[i]) * s->x,
            us[j] + (next_j - us[j]) * s->y
        );

        if (ab) {
            add_cut(ab->from);
            add_cut(ab->to);
        }
    }

    /// Drop the cuts at the ends of an open curve.
    void drop_end_cuts() {

        std::vector<double> inner;

        for (double c : cuts)
            if (!(c <= line.curve.start + 1e-12 * span || c >= line.curve.end - 1e-12 * span))
                inner.push_back(c);

        cuts = inner;
    }

    /// The pieces between the cuts.
    std::vector<Range> pieces() const {

        std::vector<Range> out;

        for (size_t k = 0; k + 1 < cuts.size(); ++k)
            out.push_back({cuts[k], cuts[k + 1]});

        if (line.curve.closed) {
            out.push_back({cuts.back(), cuts[0] + span});

            return out;
        }

        out.insert(out.begin(), Range{line.curve.start, cuts[0]});
        out.push_back({cuts.back(), line.curve.end});

        return out;
    }

    /// The pieces that keep the distance.
    std::vector<Range> kept_pieces() const {

        const std::vector<Range> all = pieces();
        std::vector<Range> kept;

        for (size_t k = 0; k < all.size(); ++k) {
            const Range& r = all[k];

            if (line.curve.distance(line.at(0.5 * (r.from + r.to))) < line.d * (1.0 - 1e-6)) {
                require(
                    line.curve.closed || (k != 0 && k + 1 != all.size()),
                    "Parallel curve cut away at open end"
                );
                continue;
            }

            for (double c : cusps)
                for (double x : {c, c + span, c - span})
                    require(
                        !(x > r.from + 1e-12 * span && x < r.to - 1e-12 * span),
                        "Trimmed parallel piece still folds"
                    );

            kept.push_back(r);
        }

        return kept;
    }

    /// Whether two points are one within what crossings are found to.
    bool close(const Vec2& a, const Vec2& b) const {
        return a.dist(b) <= 1e-5 * (1.0 + line.d);
    }

    /// Take the piece that starts where a chain ends off the rest and add it.
    void extend(std::vector<Range>& chain, std::vector<Range>& rest, std::string_view why) const {

        const Vec2 end = line.at(chain.back().to);

        for (size_t k = 0; k < rest.size(); ++k)
            if (close(line.at(rest[k].from), end)) {
                chain.push_back(rest[k]);
                rest.erase(rest.begin() + k);

                return;
            }

        throw std::runtime_error(std::string(why));
    }

    /// The pieces of an open parallel in one chain.
    std::vector<std::vector<Range>> open_chain(std::vector<Range> rest) const {

        std::vector<Range> chain = {rest.front()};
        rest.erase(rest.begin());

        while (chain.back().to < line.curve.end)
            extend(chain, rest, "Trimmed open parallel pieces do not chain");

        require(rest.empty(), "Trimmed open parallel has disconnected piece");

        return {chain};
    }

    /// The pieces of a closed parallel in loops.
    std::vector<std::vector<Range>> closed_chains(std::vector<Range> rest) const {

        std::vector<std::vector<Range>> chains;

        while (!rest.empty()) {
            std::vector<Range> loop = {rest.back()};
            rest.pop_back();

            while (!close(line.at(loop.back().to), line.at(loop.front().from)))
                extend(loop, rest, "Trimmed closed parallel pieces do not close");

            chains.push_back(loop);
        }

        return chains;
    }

    /// The chains of what is left of the parallel.
    std::vector<std::vector<Range>> chains() {

        cut_folds();
        cut_crossings();

        if (!line.curve.closed)
            drop_end_cuts();

        if (cuts.empty()) {
            require(cusps.empty(), "Parallel curve folds without crossing");

            return {std::vector<Range>{Range{line.curve.start, line.curve.end}}};
        }

        std::sort(cuts.begin(), cuts.end());
        const std::vector<Range> kept = kept_pieces();

        if (kept.empty())
            return {};

        if (line.curve.closed)
            return closed_chains(kept);

        return open_chain(kept);
    }
};

/// The chains of a plane curve's parallel, cut where it crosses itself.
std::vector<std::vector<Range>> parallel_trimmed(const Parallel& line) {

    TrimmedParallel trimmed(line.curve, line.side, line.d);

    return trimmed.chains();
}

// ═══════════════════════════════════════════════════════════════════════════
// Parallels in space
// ═══════════════════════════════════════════════════════════════════════════
/// A curve in space given by its points.
struct SpaceCurve {
    virtual ~SpaceCurve() = default;

    /// Point at a parameter.
    virtual Point at(double u) const = 0;
};

/// The parallel of a plane curve in the curve's plane.
struct LiftedParallel : SpaceCurve {
    const Parallel& line; // The parallel.

    explicit LiftedParallel(const Parallel& line) : line(line) {
    }

    Point at(double u) const override {
        return line.curve.frame.lift(line.at(u));
    }
};

/// The parallel of a meridian, held on its side of the axis.
struct MeridianParallel : SpaceCurve {
    const Parallel& line; // The parallel; its frame's second axis is the axis of revolution.

    explicit MeridianParallel(const Parallel& line) : line(line) {
    }

    Point at(double u) const override {

        const Vec2 q = line.at(u);

        return line.curve.frame.lift({std::max(0.0, q.x), q.y});
    }
};

/// The parameter at a fraction of a range, from its end where reversed.
double range_at(const Range& range, double fraction, bool reversed) {

    if (reversed)
        return range.to - (range.to - range.from) * fraction;

    return range.from + (range.to - range.from) * fraction;
}

/// The parameter a number of steps along a range, from its end where reversed.
double range_step(
    const Range& range,
    int k,
    int n,
    bool reversed
) {

    if (reversed)
        return range.to - (range.to - range.from) * k / n;

    return range.from + (range.to - range.from) * k / n;
}

/// How far a spline over a range strays from a curve between the points it goes through.
double strayed(
    const NurbsCurve& fit,
    const SpaceCurve& curve,
    const Range& range,
    bool reversed,
    int n
) {

    double err = 0.0;
    const int step = std::max(1, n / 32);

    for (int k = 0; k < n; k += step) {
        const double s = (k + 0.5) / n;
        err = std::max(err, fit.point_at(s).distance(curve.at(range_at(range, s, reversed))));
    }

    return err;
}

/// A spline through a curve in space within a twentieth of the tolerance.
Curve fit_parallel_3d(
    const SpaceCurve& curve,
    const Range& range,
    bool reversed,
    double tolerance
) {

    for (int n = 16; n <= 2048; n *= 2) {
        std::vector<Point> pts;
        std::vector<double> params;

        for (int k = 0; k <= n; ++k) {
            params.push_back(double(k) / n);
            pts.push_back(curve.at(range_step(
                range,
                k,
                n,
                reversed
            )));
        }

        const NurbsCurve fit = NurbsCurve::create_interpolated(pts, params);

        if (fit.is_valid() &&
            strayed(
                fit,
                curve,
                range,
                reversed,
                n
            ) <= 0.05 * tolerance)
            return Curve(fit);
    }

    throw std::runtime_error("Parallel curve fit exceeded sample limit");
}

/// Add the shifted breaks that lie clear of the last cut and of an end.
void cut_at_breaks(
    std::vector<double>& cuts,
    const std::vector<double>& breaks,
    double shift,
    double end,
    double gap
) {
    for (double b : breaks)
        if (b + shift > cuts.back() + gap && b + shift < end - gap)
            cuts.push_back(b + shift);
}

// ═══════════════════════════════════════════════════════════════════════════
// The layer on a face that turns about an axis
// ═══════════════════════════════════════════════════════════════════════════
/// The part of a polygon beside the axis, counter-clockwise, or nothing.
std::vector<Vec2> clip_at_axis(const std::vector<Vec2>& poly) {

    std::vector<Vec2> out;

    for (size_t i = 0; i < poly.size(); ++i) {
        const Vec2 a = poly[i];
        const Vec2 b = poly[(i + 1) % poly.size()];

        if (a.x >= -1e-12)
            out.push_back({std::max(0.0, a.x), a.y});

        if ((a.x > 1e-12 && b.x < -1e-12) || (a.x < -1e-12 && b.x > 1e-12))
            out.push_back({0.0, a.y + (b.y - a.y) * (a.x / (a.x - b.x))});
    }

    std::vector<Vec2> clean;

    for (const Vec2& p : out)
        if (clean.empty() || clean.back().dist(p) > 1e-11)
            clean.push_back(p);

    if (clean.size() >= 2 && clean.front().dist(clean.back()) <= 1e-11)
        clean.pop_back();

    if (clean.size() < 3)
        return {};

    double area2 = 0.0;

    for (size_t i = 0; i < clean.size(); ++i)
        area2 += clean[i].cross(clean[(i + 1) % clean.size()]);

    if (std::abs(area2) <= 1e-14)
        return {};

    if (area2 < 0.0)
        std::reverse(clean.begin(), clean.end());

    return clean;
}

/// Order of angles by how far they lie on from a start.
struct OnFrom {
    double start; // The start.

    bool operator()(double a, double b) const {
        return rem_euclid(a - start, tau) < rem_euclid(b - start, tau);
    }
};

/// The layer between a face that turns about an axis and its parallels.
struct TurnedSlab {
    const BRep& b; // The model.
    int face; // The face.
    const Surface& sf; // Its surface.
    double by; // Thickness, below zero into the solid.
    double tolerance; // Modelling tolerance.
    double back_by; // Thickness on the other side.
    Point origin; // A point of the axis.
    Vector axis; // Direction of the axis.
    std::vector<double> meridians = {}; // Angles of the edges along meridians.
    std::vector<Vec2> ends = {}; // Where edges about the axis and poles cross the meridian.
    double turn = tau; // Angle the face turns through.
    Vector start_out = {}; // Way out from the axis where the turn starts.
    Vec2 inner = {}; // A point within the face, in its meridian.
    Vec2 grow = {}; // The way the layer grows there.
    std::vector<BRep> parts = {}; // The parts of the layer.

    /// Coordinates of a point beside the axis and along it.
    Vec2 half_plane(const Point& p) const {
        return {off_axis(p, origin, axis).magnitude(), (p - origin).dot(axis)};
    }

    /// Angle of a point about the axis.
    double angle_of(const Point& p) const {

        const Vector q = p - origin;

        return std::atan2(q.dot(sf.y()), q.dot(sf.x()));
    }

    /// The point of a half plane.
    Point lift(const Vec2& m, const Vector& out) const {
        return origin + out * m.x + axis * m.y;
    }

    /// Take in an end of the meridian, unless it is known.
    void add_end(const Vec2& at) {

        for (const Vec2& q : ends)
            if (q.dist(at) <= 10.0 * tolerance)
                return;

        ends.push_back(at);
    }

    /// Take in the angle of an edge along a meridian; throws where it is oblique.
    void add_meridian(const Curve& c) {

        const std::pair<double, double> t = c.domain();
        std::array<Point, 5> ps;
        int off = -1;

        for (int k = 0; k < 5; ++k) {
            ps[k] = c.point_at(t.first + (t.second - t.first) * k / 4.0);

            if (off < 0 && half_plane(ps[k]).x > 10.0 * tolerance)
                off = k;
        }

        require(off >= 0, "Face of revolution has non-parallel non-meridian edge");
        const Vector normal = axis.cross(ps[off] - origin).normalized();

        for (const Point& p : ps)
            require(
                std::abs((p - origin).dot(normal)) <= 10.0 * tolerance,
                "Face of revolution bounded by oblique edge"
            );

        const double angle = angle_of(ps[off]);

        for (double known : meridians)
            if (std::abs(rem_euclid(angle - known + pi, tau) - pi) <= 1e-5)
                return;

        meridians.push_back(angle);
    }

    /// Read the bounds of the face off its edges.
    void read_bounds() {
        for (const std::pair<const int, int>& use : use_counts(b, face)) {
            const BRepEdge& edge = b.m_edges[use.first];

            if (is_pole(edge)) {
                add_end(half_plane(b.m_vertices[edge.start_vertex].point));
                continue;
            }

            const Curve c = recognized_edge_curve(b, use.first);
            const bool about = c.kind() == Curve::Kind::Circle && along_one_line(c.z(), axis) &&
                on_axis(
                    c.origin(),
                    origin,
                    axis,
                    10.0 * tolerance
                );

            if (about)
                add_end({c.radius(), (c.origin() - origin).dot(axis)});
            else if (use.second != 2)
                add_meridian(c);
        }
    }

    /// Set the turn from the meridians that bound the face.
    void set_turn(const Point& inside) {

        double from = 0.0;

        if (meridians.size() == 2) {
            const double mid = angle_of(inside);
            double a = meridians[0];
            double c = meridians[1];

            if (rem_euclid(mid - a, tau) >= rem_euclid(c - a, tau))
                std::swap(a, c);

            from = a;
            turn = rem_euclid(c - a, tau);
        } else {
            require(meridians.empty(), "Face of revolution bounded by neither 0 nor 2 meridians");
        }

        start_out = (sf.x() * std::cos(from) + sf.y() * std::sin(from)).normalized();
    }

    /// Turn a loop in the meridian's plane into a part.
    void add_part(const std::vector<Curve>& loop) {
        parts.push_back(turned(
            loop,
            origin,
            axis,
            turn,
            tolerance
        ));
    }

    /// The layer on a cylinder or a cone.
    BRep straight() {

        const Vec2 a{sf.radius(), 0.0};
        Vec2 dir{0.0, 1.0};

        if (sf.kind() == Surface::Kind::Cone)
            dir = {std::sin(sf.minor()), std::cos(sf.minor())};

        require(!ends.empty(), "Unbounded revolved face");
        double lo = 1e300;
        double hi = -1e300;

        for (const Vec2& p : ends) {
            const double s = (p - a).dot(dir);
            lo = std::min(lo, s);
            hi = std::max(hi, s);
        }

        require(hi - lo > tolerance, "Zero-length revolved face meridian");
        const Vec2 p = a + dir * lo;
        const Vec2 q = a + dir * hi;
        Vec2 m{-dir.y, dir.x};

        if (m.dot(grow) < 0.0)
            m = m * -1.0;

        const double t = std::abs(by);
        const std::vector<Vec2> raw = {p - m * back_by, q - m * back_by, q + m * t, p + m * t};
        std::vector<Vec2> mirrored;

        for (size_t k = raw.size(); k > 0; --k)
            mirrored.push_back({-raw[k - 1].x, raw[k - 1].y});

        add_polygon(clip_at_axis(raw), start_out);
        add_polygon(clip_at_axis(mirrored), start_out * -1.0);

        return union_all(std::move(parts));
    }

    /// Turn a polygon of a half plane into a part, unless it is empty.
    void add_polygon(const std::vector<Vec2>& poly, const Vector& out) {

        if (poly.empty())
            return;

        std::vector<Point> points;

        for (const Vec2& v : poly)
            points.push_back(lift(v, out));

        add_part(brep_sweep::polygon(points));
    }
};

/// The layer on a sphere or a torus, in sectors of its meridian's circle.
struct RoundSlab {
    TurnedSlab& slab; // The layer.
    Vec2 c; // Centre of the circle.
    double from = 0.0; // Angle where the face starts on it.
    double sweep = tau; // Angle the face takes of it.

    /// The arc of a circle about the centre in a half plane.
    Curve arc(
        double radius,
        double a0,
        double a1,
        const Vector& out
    ) const {

        const Point start = slab.lift(polar(c, radius, a0), out);
        const Point middle = slab.lift(polar(c, radius, 0.5 * (a0 + a1)), out);

        return brep_sweep::arc(start, middle, slab.lift(polar(c, radius, a1), out));
    }

    /// Read where the face starts on the circle and how far it goes.
    void read_sweep() {

        const double mid = angle_about(c, slab.inner);
        std::vector<double> cuts;

        for (const Vec2& p : slab.ends)
            cuts.push_back(angle_about(c, p));

        std::sort(cuts.begin(), cuts.end(), OnFrom{mid});
        from = mid;

        if (cuts.size() >= 2) {
            const double to = mid + rem_euclid(cuts.front() - mid, tau);
            from = mid - (tau - rem_euclid(cuts.back() - mid, tau));
            sweep = to - from;
        } else if (cuts.size() == 1) {
            from = cuts[0];
        }
    }

    /// Parts of a sector on either side of the axis.
    std::vector<Range> split_at_axis(double radius, const Range& angles) const {

        if (!(radius > c.x + slab.tolerance))
            return {angles};

        const double da = std::acos(std::clamp(-c.x / radius, -1.0, 1.0));
        std::vector<double> splits = {angles.from, angles.to};

        for (int m = -2; m <= 2; ++m)
            for (double cross : {da + m * tau, -da + m * tau})
                if (cross > angles.from + 1e-9 && cross < angles.to - 1e-9)
                    splits.push_back(cross);

        std::sort(splits.begin(), splits.end());
        std::vector<Range> out;

        for (size_t j = 0; j + 1 < splits.size(); ++j)
            out.push_back({splits[j], splits[j + 1]});

        return out;
    }

    /// Whether the circle's point at an angle lies beside the axis.
    bool beside(double radius, double angle) const {
        return polar(c, radius, angle).x >= -slab.tolerance;
    }

    /// The loop about a sector between two radii.
    std::vector<Curve> sector_loop(const Range& radii, const Range& s, const Vector& out) const {

        const double tolerance = slab.tolerance;
        const double middle = 0.5 * (s.from + s.to);
        const Point outer_from = slab.lift(polar(c, radii.to, s.from), out);
        const Point outer_to = slab.lift(polar(c, radii.to, s.to), out);
        std::vector<Curve> loop;

        if (radii.from > tolerance && beside(radii.from, s.from) && beside(radii.from, middle) &&
            beside(radii.from, s.to)) {
            const Point inner_to = slab.lift(polar(c, radii.from, s.to), out);
            const Point inner_from = slab.lift(polar(c, radii.from, s.from), out);
            loop.push_back(
                arc(
                    radii.to,
                    s.from,
                    s.to,
                    out
                )
            );
            loop.push_back(Curve::line(outer_to, inner_to));
            loop.push_back(
                arc(
                    radii.from,
                    s.to,
                    s.from,
                    out
                )
            );
            loop.push_back(Curve::line(inner_from, outer_from));
        } else if (radii.from <= tolerance && c.x >= -tolerance) {
            const Point centre = slab.lift({std::max(0.0, c.x), c.y}, out);
            loop.push_back(
                arc(
                    radii.to,
                    s.from,
                    s.to,
                    out
                )
            );

            if (outer_to.distance(centre) > tolerance)
                loop.push_back(Curve::line(outer_to, centre));

            if (centre.distance(outer_from) > tolerance)
                loop.push_back(Curve::line(centre, outer_from));
        } else {
            require(
                radii.from <= c.x + tolerance,
                "Clipped torus inner arc requires exact root split"
            );
        }

        return loop;
    }

    /// Turn a sector between two radii into parts.
    void add_sector(const Range& radii, const Range& angles, const Vector& out) {
        for (const Range& s : split_at_axis(radii.to, angles)) {
            if (polar(c, radii.to, 0.5 * (s.from + s.to)).x <= slab.tolerance)
                continue;

            const double least = std::max(0.0, radii.from);

            if (slab.turn < tau - 1e-6)
                require(
                    beside(least, s.from) && beside(least, s.to),
                    "Partial revolution slab crosses axis"
                );

            const std::vector<Curve> loop = sector_loop(radii, s, out);

            if (!loop.empty())
                slab.add_part(loop);
        }
    }

    /// The layer between two whole circles that stay clear of the axis.
    BRep ring(const Range& radii) const {

        const Point centre = slab.origin + slab.start_out * c.x + slab.axis * c.y;
        const Curve outer = Curve::circle(
            centre,
            slab.start_out,
            slab.axis,
            radii.to
        );
        const Curve hole = Curve::circle(
            centre,
            slab.start_out * -1.0,
            slab.axis,
            radii.from
        );
        const BRep profile = brep_sweep::face({outer}, {{hole}}, slab.tolerance);

        return brep_sweep::revolve(
            profile,
            slab.origin,
            slab.axis,
            slab.turn,
            slab.tolerance
        );
    }

    /// The layer between two radii.
    BRep build(const Range& radii) {

        const double tolerance = slab.tolerance;

        if (sweep >= tau - 1e-6 && radii.from > tolerance && c.x > radii.to + tolerance)
            return ring(radii);

        const int count = std::max(1, static_cast<int>(std::ceil(sweep / pi)));

        for (int i = 0; i < count; ++i) {
            const double a0 = from + sweep * i / count;
            const double a1 = from + sweep * (i + 1) / count;

            if (radii.to > tolerance)
                add_sector({std::max(0.0, radii.from), radii.to}, {a0, a1}, slab.start_out);

            if (slab.sf.kind() == Surface::Kind::Sphere && radii.from < -tolerance)
                add_sector({0.0, -radii.from}, {-a1, -a0}, slab.start_out * -1.0);
        }

        return union_all(std::move(slab.parts));
    }
};

/// The layer on a sphere or a torus; empty where the face is worn away.
BRep round_slab(TurnedSlab& slab) {

    const Surface& sf = slab.sf;
    const bool ball = sf.kind() == Surface::Kind::Sphere;
    double r;

    if (ball)
        r = sf.radius();
    else
        r = sf.minor();

    double centre;

    if (ball)
        centre = 0.0;
    else
        centre = sf.radius();

    RoundSlab round{slab, {centre, 0.0}};
    round.read_sweep();
    const bool out = slab.grow.dot(slab.inner - round.c) > 0.0;
    const double t = std::abs(slab.by);
    double r0;

    if (out)
        r0 = r - slab.back_by;
    else
        r0 = r - t;

    double r1;

    if (out)
        r1 = r + t;
    else
        r1 = r + slab.back_by;

    if (r1 <= slab.tolerance && r0 >= -slab.tolerance)
        return BRep();

    return round.build({r0, r1});
}

/// The layer on a cylinder, cone, sphere or torus, with one of another thickness behind it.
BRep turned_slab(
    const BRep& b,
    int face,
    const Surface& sf,
    double by,
    double tolerance,
    double back_by = 0.0
) {

    TurnedSlab slab{b, face, sf, by, tolerance, back_by, sf.origin(), sf.z().normalized()};
    slab.read_bounds();
    const Sample inside = need_sample(b, face, "Face of revolution has no interior sample");
    slab.inner = slab.half_plane(inside.at);
    const Vector q = off_axis(inside.at, slab.origin, slab.axis);
    Vector out;

    if (q.magnitude() > 1e-12)
        out = q.normalized();
    else
        out = sf.x();

    slab.grow = Vec2{inside.out.dot(out), inside.out.dot(slab.axis)} * sign_of(by);
    slab.set_turn(inside.at);

    if (sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone)
        return slab.straight();

    return round_slab(slab);
}

// ═══════════════════════════════════════════════════════════════════════════
// The layer on an extruded face
// ═══════════════════════════════════════════════════════════════════════════
/// A curve and the direction it is extruded along.
struct Extruded {
    Curve curve; // The curve.
    Vector up; // The direction.
};

/// Whether two curves are one moved along a direction square to both.
bool slides_square(
    const NurbsCurve& c0,
    const NurbsCurve& c1,
    const Vector& delta,
    const Vector& axis
) {

    const double slack = 1e-8 * (1.0 + delta.magnitude());
    const std::pair<double, double> u = c0.domain();
    const Point p0 = c0.point_at(u.first);

    for (int k = 0; k <= 16; ++k) {
        const double t = u.first + (u.second - u.first) * k / 16.0;

        if ((c1.point_at(t) - c0.point_at(t) - delta).magnitude() > slack ||
            std::abs((c0.point_at(t) - p0).dot(axis)) > slack)
            return false;
    }

    return true;
}

/// The curve and the direction of a surface of extrusion, or none.
std::optional<Extruded> detect_extrusion(const Surface& srf) {

    if (srf.kind() == Surface::Kind::Extrusion) {
        const Extruded found{srf.profile(), srf.z().normalized()};

        if (!found.curve.is_valid())
            return {};

        return found;
    }

    if (srf.kind() != Surface::Kind::Nurbs)
        return {};

    const NurbsSurface& ns = srf.nurbs();

    for (int dir : {1, 0}) {
        if (ns.degree(dir) != 1 || ns.cv_count(dir) != 2)
            continue;

        const std::pair<double, double> a = ns.domain(dir);
        const NurbsCurve c0 = ns.iso_curve(1 - dir, a.first);
        const NurbsCurve c1 = ns.iso_curve(1 - dir, a.second);

        if (!c0.is_valid() || !c1.is_valid())
            continue;

        const Vector delta = c1.point_at(c1.domain_start()) - c0.point_at(c0.domain_start());
        const double h = delta.magnitude();

        if (h <= 1e-12)
            continue;

        const Vector axis = delta * (1.0 / h);

        if (slides_square(
            c0,
            c1,
            delta,
            axis
        ))
            return Extruded{Curve::recognized(c0, 1e-10), axis};
    }

    return {};
}

/// How far a closed curve's parameter goes round once, or zero for an open one.
double period_of(const Curve& curve) {

    if (curve.period() > 0.0)
        return curve.period();

    const std::pair<double, double> u = curve.domain();

    if (curve.is_closed())
        return u.second - u.first;

    return 0.0;
}

/// The breaks of a spline's spans.
std::vector<double> span_breaks(const Curve& curve) {

    if (curve.kind() == Curve::Kind::Nurbs)
        return curve.nurbs().get_span_vector();

    return {};
}

/// The side of an extruded curve its face looks out to: one for the left.
double extruded_side(const Curve& curve, const Frame2& frame, const Sample& sample) {

    const double u = curve.closest_parameter(frame.lift(frame.point(sample.at)));

    return sign_of(frame.vector(curve.evaluate(u, 1)[1]).perp().dot(frame.vector(sample.out)));
}

/// The heights between which a face lies along a direction; throws where an edge is oblique.
Range extruded_heights(
    const BRep& b,
    int face,
    const Point& base,
    const Vector& up,
    double tolerance
) {

    Range heights{1e300, -1e300};

    for (const BRepRef& u : face_uses(b, face)) {
        require(!is_pole(b.m_edges[u.index]), "Extrusion face has pole");
        const Curve ec = recognized_edge_curve(b, u.index);
        const std::pair<double, double> t = ec.domain();
        const double h0 = (ec.point_at(t.first) - base).dot(up);
        const double h1 = (ec.point_at(t.second) - base).dot(up);
        const double hm = (ec.point_at(0.5 * (t.first + t.second)) - base).dot(up);

        if (std::abs(h0 - hm) <= 10.0 * tolerance && std::abs(h1 - hm) <= 10.0 * tolerance) {
            heights.from = std::min(heights.from, hm);
            heights.to = std::max(heights.to, hm);
        } else {
            require(
                ec.kind() == Curve::Kind::Line && along_one_line(ec.x(), up),
                "Extrusion face bounded by oblique edge"
            );
        }
    }

    require(heights.to - heights.from > tolerance, "Extrusion face has zero height");

    return heights;
}

/// A loop of curves and twice the area it encloses.
struct AreaLoop {
    double area; // Twice the area.
    std::vector<Curve> curves; // The curves.
};

/// Whether a loop encloses more than another.
bool encloses_more(const AreaLoop& a, const AreaLoop& b) {
    return a.area > b.area;
}

/// The loop of a closed curve moved to the foot of its extrusion.
AreaLoop own_loop(const Stretch2D& st, const Vector& up, double lo) {

    double area = 0.0;
    const int m = 128;

    for (int k = 0; k < m; ++k) {
        const double t0 = st.start + (st.end - st.start) * k / m;
        const double t1 = st.start + (st.end - st.start) * (k + 1) / m;
        area += st.at(t0).p.cross(st.at(t1).p);
    }

    return {
        std::abs(area),
        {st.curve.transformed(Xform::translation(up[0] * lo, up[1] * lo, up[2] * lo))}
    };
}

/// The loop of a chain of a parallel's pieces, a single piece in two halves.
AreaLoop parallel_loop(
    const Parallel& line,
    std::vector<Range> ranges,
    double period,
    double tolerance
) {

    if (ranges.size() == 1 && ranges[0].to - ranges[0].from < period - 1e-9) {
        const double mid = 0.5 * (ranges[0].from + ranges[0].to);
        ranges = {{ranges[0].from, mid}, {mid, ranges[0].to}};
    }

    AreaLoop loop{0.0, {}};
    double area = 0.0;

    for (const Range& r : ranges) {
        loop.curves.push_back(fit_parallel_3d(
            LiftedParallel(line),
            r,
            false,
            tolerance
        ));
        const int m = 64;

        for (int k = 0; k < m; ++k)
            area += line.at(range_step(
                r,
                k,
                m,
                false
            ))
                .cross(line.at(range_step(
                    r,
                    k + 1,
                    m,
                    false
                )));
    }

    loop.area = std::abs(area);

    return loop;
}

/// The layer on a face that a closed curve sweeps along a direction square to it.
BRep extruded_slab(
    const BRep& b,
    int face,
    const Extruded& swept,
    double by,
    double tolerance
) {

    const Curve& curve = swept.curve;
    const Vector& up = swept.up;
    const double u0 = curve.domain().first;
    const double period = period_of(curve);
    require(period > 0.0, "Open extrusion slab falls back to sewn face thicken");
    const Point base = curve.point_at(u0);
    const Range heights = extruded_heights(
        b,
        face,
        base,
        up,
        tolerance
    );
    const Vector fx = square_to(up);
    const Frame2 frame{base + up * heights.from, fx, up.cross(fx)};
    const Sample inside = need_sample(b, face, "Extrusion face has no interior");
    const double side = extruded_side(curve, frame, inside) * sign_of(by);
    const Stretch2D st{curve, frame, u0, u0 + period, true, span_breaks(curve)};
    const Parallel line{st, side, std::abs(by)};
    std::vector<AreaLoop> loops = {own_loop(st, up, heights.from)};

    for (const std::vector<Range>& chain : parallel_trimmed(line))
        loops.push_back(parallel_loop(
            line,
            chain,
            period,
            tolerance
        ));

    std::sort(loops.begin(), loops.end(), encloses_more);
    std::vector<std::vector<Curve>> holes;

    for (size_t i = 1; i < loops.size(); ++i)
        holes.push_back(loops[i].curves);

    const BRep profile = brep_sweep::face(loops[0].curves, holes, tolerance);

    return brep_sweep::extrude(profile, up * (heights.to - heights.from), tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// The layer on a face of revolution
// ═══════════════════════════════════════════════════════════════════════════
/// A meridian and the axis it turns about.
struct Revolved {
    Point origin; // A point of the axis.
    Vector axis; // Direction of the axis.
    Curve meridian; // The meridian.
};

/// The longest way from an axis out to a part of a curve.
template <typename Line>
Vector widest_out(
    const Line& line,
    const Range& range,
    const Point& origin,
    const Vector& axis
) {

    Vector widest(0, 0, 0);

    for (int k = 0; k <= 16; ++k) {
        const Vector out = off_axis(
            line.point_at(range.from + (range.to - range.from) * k / 16.0),
            origin,
            axis
        );

        if (out.magnitude() > widest.magnitude())
            widest = out;
    }

    return widest;
}

/// The middle one of three circles along a surface that share an axis, or none.
std::optional<Curve> middle_circle(const NurbsSurface& ns, int rot) {

    const std::pair<double, double> v = ns.domain(1 - rot);
    std::vector<Curve> circles;

    for (double f : {0.25, 0.5, 0.75}) {
        const Curve rec = Curve::recognized(
            ns.iso_curve(rot, v.first + (v.second - v.first) * f),
            1e-9
        );

        if (rec.kind() != Curve::Kind::Circle || !rec.is_closed())
            return {};

        circles.push_back(rec);
    }

    const Vector z = circles[1].z().normalized();
    const Point o = circles[1].origin();

    for (int k : {0, 2})
        if (circles[k].z().cross(z).magnitude() > 1e-6 ||
            (circles[k].origin() - o).cross(z).magnitude() > 1e-6)
            return {};

    return circles[1];
}

/// Whether a curve lies in the half plane on one side of an axis.
bool in_half_plane(
    const NurbsCurve& line,
    const Range& range,
    const Point& origin,
    const Vector& axis,
    const Vector& out
) {

    const Vector normal = axis.cross(out);

    for (int k = 0; k <= 32; ++k) {
        const Vector off = off_axis(
            line.point_at(range.from + (range.to - range.from) * k / 32.0),
            origin,
            axis
        );

        if (std::abs(off.dot(normal)) > 1e-7 * (1.0 + out.magnitude()) || off.dot(out) < -1e-7)
            return false;
    }

    return true;
}

/// The meridian and the axis of a surface of revolution, or none.
std::optional<Revolved> detect_revolution(const Surface& srf) {

    if (srf.kind() == Surface::Kind::Revolution) {
        const Revolved found{srf.origin(), srf.z().normalized(), srf.profile()};

        if (!found.meridian.is_valid())
            return {};

        return found;
    }

    if (srf.kind() != Surface::Kind::Nurbs)
        return {};

    const NurbsSurface& ns = srf.nurbs();

    for (int rot = 0; rot < 2; ++rot) {
        const std::optional<Curve> circle = middle_circle(ns, rot);

        if (!circle)
            continue;

        const Vector z = circle->z().normalized();
        const Point o = circle->origin();
        const NurbsCurve line = ns.iso_curve(1 - rot, ns.domain(rot).first);

        if (!line.is_valid())
            continue;

        const std::pair<double, double> v = ns.domain(1 - rot);
        const Range range{v.first, v.second};
        const Vector widest = widest_out(
            line,
            range,
            o,
            z
        );

        if (widest.magnitude() <= 1e-9)
            continue;

        if (in_half_plane(
            line,
            range,
            o,
            z,
            widest.normalized()
        ))
            return Revolved{o, z, Curve::recognized(line, 1e-10)};
    }

    return {};
}

/// The side of a meridian its face looks out to: one for the left.
double revolved_side(const Curve& meridian, const Frame2& frame, const Sample& sample) {

    const Vector q = off_axis(sample.at, frame.o, frame.y);
    Vector out;

    if (q.magnitude() > 1e-12)
        out = q.normalized();
    else
        out = frame.x;

    const Vec2 normal{sample.out.dot(out), sample.out.dot(frame.y)};
    const double v = meridian.closest_parameter(
        frame.lift({q.magnitude(), (sample.at - frame.o).dot(frame.y)})
    );

    return sign_of(frame.vector(meridian.evaluate(v, 1)[1]).perp().dot(normal));
}

/// Require every edge of a face that is no seam to be a circle about the axis.
void check_parallels(
    const BRep& b,
    const std::map<int, int>& uses,
    const Revolved& swept,
    double tolerance
) {
    for (const std::pair<const int, int>& use : uses) {
        if (b.m_edges[use.first].degenerated || use.second == 2)
            continue;

        const Curve c = recognized_edge_curve(b, use.first);
        const bool about = c.kind() == Curve::Kind::Circle && along_one_line(c.z(), swept.axis) &&
            on_axis(
                c.origin(),
                swept.origin,
                swept.axis,
                10.0 * tolerance
            );
        require(about, "Surface of revolution face has non-parallel edge");
    }
}

/// The part of the meridian between the circles and poles that bound a face.
Range face_range(const BRep& b, const std::map<int, int>& uses, const Revolved& swept) {

    const std::pair<double, double> all = swept.meridian.domain();
    const Vector out = widest_out(
        swept.meridian,
        {all.first, all.second},
        swept.origin,
        swept.axis
    )
        .normalized();
    double lo = all.second;
    double hi = all.first;

    for (const std::pair<const int, int>& use : uses) {
        const BRepEdge& edge = b.m_edges[use.first];

        if (use.second == 2 && !edge.degenerated)
            continue;

        const Point p = b.m_vertices[edge.start_vertex].point;
        const double rho = off_axis(p, swept.origin, swept.axis).magnitude();
        const double v = swept.meridian.closest_parameter(
            swept.origin + out * rho + swept.axis * (p - swept.origin).dot(swept.axis)
        );
        lo = std::min(lo, v);
        hi = std::max(hi, v);
    }

    if (hi > lo + 1e-9)
        return {lo, hi};

    return {all.first, all.second};
}

/// The loop between a meridian and its parallel.
std::vector<Curve> meridian_loop(
    const Parallel& line,
    const std::vector<Range>& pieces,
    double tolerance
) {

    const Stretch2D& st = line.curve;
    const MeridianParallel moved(line);
    Curve own = st.curve;
    own.set_domain(st.start, st.end);
    std::vector<Curve> loop = {own};
    const Vec2 last = st.at(st.end).p;
    const Vec2 first = st.at(st.start).p;
    const Point c1 = st.frame.lift({std::max(0.0, last.x), last.y});
    const Point q1 = moved.at(st.end);

    if (c1.distance(q1) > tolerance)
        loop.push_back(Curve::line(c1, q1));

    for (size_t k = pieces.size(); k > 0; --k)
        loop.push_back(fit_parallel_3d(
            moved,
            pieces[k - 1],
            true,
            tolerance
        ));

    const Point c0 = st.frame.lift({std::max(0.0, first.x), first.y});
    const Point q0 = moved.at(st.start);

    if (q0.distance(c0) > tolerance)
        loop.push_back(Curve::line(q0, c0));

    return loop;
}

/// The layer on a face that a meridian sweeps about an axis.
BRep revolved_slab(
    const BRep& b,
    int face,
    const Revolved& swept,
    double by,
    double tolerance
) {

    const std::map<int, int> uses = use_counts(b, face);
    check_parallels(
        b,
        uses,
        swept,
        tolerance
    );
    const Range range = face_range(b, uses, swept);
    const Vector widest = widest_out(
        swept.meridian,
        range,
        swept.origin,
        swept.axis
    );
    require(widest.magnitude() > tolerance, "Revolution meridian lies on axis");
    const Frame2 frame{swept.origin, widest.normalized(), swept.axis};
    const Sample inside = need_sample(b, face, "Revolution face has no interior");
    const double side = revolved_side(swept.meridian, frame, inside) * sign_of(by);
    const Stretch2D
        st{swept.meridian, frame, range.from, range.to, false, span_breaks(swept.meridian)};
    const Parallel line{st, side, std::abs(by)};
    const std::vector<std::vector<Range>> chains = parallel_trimmed(line);
    require(!chains.empty() && !chains[0].empty(), "Revolution meridian parallel vanished");

    for (const Range& r : chains[0])
        for (int k = 0; k <= 64; ++k)
            require(
                line.at(r.from + (r.to - r.from) * k / 64.0).x >= -tolerance,
                "Revolution meridian parallel carried past axis"
            );

    return turned(
        meridian_loop(line, chains[0], tolerance),
        swept.origin,
        swept.axis,
        tau,
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// The surface a ball sweeps between two faces
// ═══════════════════════════════════════════════════════════════════════════
/// Where a ball stands and the normals of the two faces it touches.
struct BallStand {
    Point c; // Centre.
    Vector n0; // Normal of the first face.
    Vector n1; // Normal of the second face.
};

/// The way a ball takes along a crease.
struct BallPath {
    virtual ~BallPath() = default;

    /// The ball at a parameter.
    virtual BallStand at(double u) const = 0;
};

/// The rails of a canal: both sides, the weighted middle and its weight, and the point beyond it.
constexpr int rail_count = 5;

/// A point of each rail at one parameter.
struct CanalStation {
    std::array<Point, rail_count> rail; // The points.
};

/// The canal surface of a ball along a path, in pieces.
struct Canal {
    const BallPath& path; // The path.
    double radius; // Radius of the ball.
    double fit; // How near the rails must come.
    int rails; // How many rails are fitted: four, or five with the point beyond.
    int least; // Least number of steps.

    /// The rails at a parameter: an arc's ends, middle point and weight, and the point beyond.
    CanalStation at(double u) const {

        const BallStand s = path.at(u);
        const Vector n0 = s.n0.normalized();
        const Vector n1 = s.n1.normalized();
        const Point p = s.c + n0 * radius;
        const Point q = s.c + n1 * radius;
        const Point m = p + (q - p) * 0.5;
        const double reach = s.c.distance(m);
        require(reach > 1e-9 * radius, "Canal wedge faces are opposite");
        const double omega = reach / radius;
        const Point w = s.c + (m - s.c) * (radius * radius / (reach * reach));

        return {
            {
                p,
                q,
                Point(w[0] * omega, w[1] * omega, w[2] * omega),
                Point(omega, 0.0, 0.0),
                w + (w - m) * 2.0
            }
        };
    }
};

/// A piece of a canal: its surface and the rails along its sides.
struct CanalPiece {
    NurbsSurface conics; // The surface, an arc across at every parameter.
    NurbsCurve rail0; // Side along the first face.
    NurbsCurve rail1; // Side along the second face.
    NurbsCurve beyond; // Points beyond the arcs' middle control points.
};

/// The rails of one piece of a canal, fitted at ever more steps.
struct RailFit {
    const Canal& canal; // The canal.
    Range range; // The piece's parameters.
    std::array<Vector, rail_count> start = {}; // Derivative of each rail at the start.
    std::array<Vector, rail_count> end = {}; // Derivative of each rail at the end.
    std::array<NurbsCurve, rail_count> curves = {}; // The rails.
    std::vector<CanalStation> known = {}; // Stations at every step.
    std::vector<CanalStation> probes = {}; // Stations between the steps.

    /// Parameter a number of steps along the piece.
    double step(double k, int n) const {
        return range.from + (range.to - range.from) * k / n;
    }

    /// Set the derivatives at both ends from five stations beside each.
    void set_ends() {

        const double du = 1e-3 * (range.to - range.from);
        std::array<CanalStation, 5> s0;
        std::array<CanalStation, 5> s1;

        for (int m = 0; m < 5; ++m) {
            s0[m] = canal.at(range.from + m * du);
            s1[m] = canal.at(range.to - m * du);
        }

        const std::array<double, 5> weights{25.0, -48.0, 36.0, -16.0, 3.0};

        for (int i = 0; i < canal.rails; ++i) {
            std::array<Vector, 5> a;
            std::array<Vector, 5> b;

            for (int m = 0; m < 5; ++m) {
                a[m] = Vector(s0[m].rail[i][0], s0[m].rail[i][1], s0[m].rail[i][2]) * -weights[m];
                b[m] = Vector(s1[m].rail[i][0], s1[m].rail[i][1], s1[m].rail[i][2]) * weights[m];
            }

            start[i] = (a[0] + a[1] + a[2] + a[3] + a[4]) * (1.0 / (12.0 * du));
            end[i] = (b[0] + b[1] + b[2] + b[3] + b[4]) * (1.0 / (12.0 * du));
        }
    }

    /// How many steps lie between two probes.
    static int stride(int n) {
        return std::max(1, n / 16);
    }

    /// How far a rail strays from the probes.
    double strayed(const NurbsCurve& curve, int i, int n) const {

        double err = 0.0;

        for (size_t p = 0; p < probes.size(); ++p) {
            const double u = step(static_cast<int>(p) * stride(n) + 0.5, n);
            err = std::max(err, curve.point_at(u).distance(probes[p].rail[i]));
        }

        return err;
    }

    /// Fit a rail through the stations and return how far it strays.
    double fit_rail(int i, int n) {

        std::vector<double> params;
        std::vector<Point> points;

        for (int k = 0; k <= n; ++k) {
            params.push_back(step(k, n));
            points.push_back(known[k].rail[i]);
        }

        curves[i] = NurbsCurve::create_interpolated_with_end_derivatives(
            points,
            params,
            start[i],
            end[i]
        );
        const double err = strayed(curves[i], i, n);
        const bool valid = curves[i].is_valid();

        if (err < canal.fit && valid)
            return err;

        const NurbsCurve other = NurbsCurve::create_interpolated(points, params);

        if (!other.is_valid())
            return err;

        const double other_err = strayed(other, i, n);

        if (valid && !(other_err < err))
            return err;

        curves[i] = other;

        return other_err;
    }

    /// Fit every rail at a number of steps and return how far the worst strays.
    double fit_all(int n) {

        probes.clear();

        for (int k = 0; k < n; k += stride(n))
            probes.push_back(canal.at(step(k + 0.5, n)));

        double worst = 0.0;

        for (int i = 0; i < canal.rails; ++i)
            worst = std::max(worst, fit_rail(i, n));

        return worst;
    }

    /// Put a station between every two.
    void refine(int n) {

        std::vector<CanalStation> next;

        for (int k = 0; k < n; ++k) {
            next.push_back(known[k]);

            if (k % stride(n) == 0)
                next.push_back(probes[k / stride(n)]);
            else
                next.push_back(canal.at(step(k + 0.5, n)));
        }

        next.push_back(known[n]);
        known = next;
    }

    /// Fit the rails within the canal's fit.
    void fit() {

        set_ends();
        const int first = std::max(16, canal.least);

        for (int k = 0; first <= 2048 && k <= first; ++k)
            known.push_back(canal.at(step(k, first)));

        for (int n = first; n <= 2048; n *= 2) {
            if (fit_all(n) < canal.fit)
                return;

            refine(n);
        }

        throw std::runtime_error("Canal wedge surface could not meet tolerance");
    }

    /// The surface of arcs between the first two rails.
    NurbsSurface conics() const {

        const int count = curves[0].cv_count();
        NurbsSurface surface(
            3,
            true,
            curves[0].order(),
            3,
            count,
            3
        );

        for (int i = 0; i < surface.nurbsknot_count(0); ++i)
            surface.set_nurbsknot(0, i, curves[0].nurbsknot(i));

        const std::array<double, 4> knots{0.0, 0.0, 1.0, 1.0};

        for (int j = 0; j < 4; ++j)
            surface.set_nurbsknot(1, j, knots[j]);

        for (int i = 0; i < count; ++i) {
            const Point w = curves[2].get_cv(i);
            const double omega = curves[3].get_cv(i)[0];
            require(omega > 0.0, "Canal wedge weight non-positive");
            surface.set_cv(i, 0, curves[0].get_cv(i));
            surface.set_cv(i, 1, Point(w[0] / omega, w[1] / omega, w[2] / omega));
            surface.set_cv(i, 2, curves[1].get_cv(i));
            surface.set_weight(i, 1, omega);
        }

        return surface;
    }
};

/// The parameters at which a canal is parted: the breaks within, or its middle.
std::vector<double> canal_breaks(const Range& range, const std::vector<double>& breaks) {

    std::vector<double> cuts = {range.from};
    cut_at_breaks(
        cuts,
        breaks,
        0.0,
        range.to,
        1e-9 * (range.to - range.from)
    );

    if (cuts.size() == 1)
        cuts.push_back(0.5 * (range.from + range.to));

    cuts.push_back(range.to);

    return cuts;
}

/// The pieces of a canal between its breaks.
CanalPiece canal_piece(const Canal& canal, const Range& range) {

    RailFit rails{canal, range};
    rails.fit();

    return {rails.conics(), rails.curves[0], rails.curves[1], rails.curves[4]};
}

/// The sewn surfaces of a closed canal and the rails along its sides.
struct CanalRing {
    std::vector<BRep> conics; // The surfaces.
    std::vector<NurbsCurve> rail0; // Sides along the first face.
    std::vector<NurbsCurve> rail1; // Sides along the second face.
};

/// The canal of a ball that runs once round a closed path.
CanalRing canal_ring(
    const BallPath& path,
    const Range& range,
    double d,
    const std::vector<double>& breaks,
    int least,
    double tolerance
) {

    const Canal canal{path, d, 0.05 * tolerance, 4, least};
    const std::vector<double> cuts = canal_breaks(range, breaks);
    CanalRing ring;

    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
        const CanalPiece piece = canal_piece(canal, {cuts[k], cuts[k + 1]});
        ring.conics.push_back(brep_sew::face(piece.conics, tolerance));
        ring.rail0.push_back(piece.rail0);
        ring.rail1.push_back(piece.rail1);
    }

    return ring;
}

/// The wedge between a closed canal and the point beyond each of its arcs.
BRep canal_wedge(
    const BallPath& path,
    const Range& range,
    double d,
    const std::vector<double>& breaks,
    double tolerance
) {

    const Canal canal{path, d, 0.01 * tolerance, 5, 16};
    const std::vector<double> cuts = canal_breaks(range, breaks);
    std::vector<BRep> sheets;

    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
        const CanalPiece piece = canal_piece(canal, {cuts[k], cuts[k + 1]});
        sheets.push_back(brep_sew::face(piece.conics, tolerance));
        sheets.push_back(
            brep_sew::face(Primitives::create_ruled(piece.rail1, piece.beyond), tolerance)
        );
        sheets.push_back(
            brep_sew::face(Primitives::create_ruled(piece.beyond, piece.rail0), tolerance)
        );
    }

    return brep_sew::solid(sheets, tolerance);
}

/// A planar face bounded by rails.
BRep rail_cap(const std::vector<NurbsCurve>& rails, double tolerance) {

    std::vector<Curve> loop;

    for (const NurbsCurve& c : rails)
        loop.push_back(Curve(c));

    return brep_sweep::face(loop, {}, tolerance);
}

/// The solid between two canals: a cap on either, sewn from one that looks out, and a ruled wall.
BRep canal_cylinder(const CanalRing& bot, const CanalRing& top, double tolerance) {

    require(
        bot.rail1.size() == top.rail1.size() && !bot.rail1.empty(),
        "Mismatched canal piece counts"
    );
    std::vector<BRep> sheets;
    sheets.push_back(rail_cap(bot.rail0, tolerance));
    sheets.push_back(rail_cap(top.rail0, tolerance));
    const std::optional<Sample> foot = face_sample(sheets[0], 0);

    if (foot && foot->out.dot(top.rail0[0].point_at(top.rail0[0].domain_start()) - foot->at) > 0.0)
        std::swap(sheets[0], sheets[1]);

    sheets.insert(sheets.end(), bot.conics.begin(), bot.conics.end());
    sheets.insert(sheets.end(), top.conics.begin(), top.conics.end());

    for (size_t i = 0; i < bot.rail1.size(); ++i)
        sheets.push_back(
            brep_sew::face(Primitives::create_ruled(bot.rail1[i], top.rail1[i]), tolerance)
        );

    return brep_sew::solid(sheets, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Prisms on a closed curve
// ═══════════════════════════════════════════════════════════════════════════
/// A prism between two flat caps square to its wall, a closed curve extruded.
struct Prism {
    Extruded swept; // The curve and its direction.
    double period = 0.0; // How far its parameter goes round once.
    Point base; // The curve's first point.
    int wall = -1; // The extruded face.
    double lo = 1e300; // Height of the lower cap above the first point.
    double hi = -1e300; // Height of the upper cap.
};

/// Read a prism off a solid of three faces.
Prism prism_of(const BRep& s) {

    Prism prism;

    for (int f = 0; f < 3; ++f) {
        if (recognized_face_surface(s, f).kind() == Surface::Kind::Plane)
            continue;

        const std::optional<Extruded> swept = detect_extrusion(stored_surface(s, f));
        require(prism.wall < 0 && swept, "Prism wall is not an extrusion");
        prism.swept = *swept;
        prism.wall = f;
    }

    require(prism.wall >= 0, "No extrusion wall in prism");
    prism.period = period_of(prism.swept.curve);
    require(prism.period > 0.0, "Open extrusion prism");
    prism.base = prism.swept.curve.point_at(prism.swept.curve.domain().first);

    for (int f = 0; f < 3; ++f) {
        if (f == prism.wall)
            continue;

        const std::optional<Sample> cap = face_sample(s, f);
        require(
            cap && along_one_line(cap->out, prism.swept.up),
            "Prism cap is not perpendicular to extrusion"
        );
        const double h = (cap->at - prism.base).dot(prism.swept.up);
        prism.lo = std::min(prism.lo, h);
        prism.hi = std::max(prism.hi, h);
    }

    return prism;
}

/// The outline of a prism in a plane at a height, parted in eight where it is no spline.
Stretch2D prism_outline(const Prism& prism, double height) {

    const Curve& curve = prism.swept.curve;
    const Vector& up = prism.swept.up;
    const double u0 = curve.domain().first;
    const Vector fx = square_to(up);
    std::vector<double> breaks = span_breaks(curve);

    if (curve.kind() != Curve::Kind::Nurbs)
        for (int q = 1; q < 8; ++q)
            breaks.push_back(u0 + prism.period * q / 8.0);

    return {
        curve,
        {prism.base + up * height, fx, up.cross(fx)},
        u0,
        u0 + prism.period,
        true,
        breaks
    };
}

/// The way of a ball along the rim of a prism's cap.
struct RimPath : BallPath {
    const Parallel& line; // The parallel of the prism's outline.
    Point cap; // The outline's first point carried to the cap.
    Vector normal; // Normal out of the cap.

    RimPath(const Parallel& line, const Point& cap, const Vector& normal)
        : line(line),
        cap(cap),
        normal(normal) {
    }

    BallStand at(double u) const override {

        const Frame2 frame{cap, line.curve.frame.x, line.curve.frame.y};
        const Jet2 j = line.curve.at(u);
        const Vec2 out = j.d.perp() * (line.side / std::max(j.d.norm(), 1e-300));

        return {frame.lift(j.p), normal, frame.x * out.x + frame.y * out.y};
    }
};

/// The canal along the rim of a prism's upper or lower cap.
CanalRing cap_ring(
    const Prism& prism,
    const Parallel& line,
    bool top,
    int least,
    double tolerance
) {

    const Vector& up = prism.swept.up;
    double height;

    if (top)
        height = prism.hi;
    else
        height = prism.lo;

    double sign;

    if (top)
        sign = 1.0;
    else
        sign = -1.0;

    const RimPath path(line, prism.base + up * height, up * sign);

    return canal_ring(
        path,
        {line.curve.start, line.curve.end},
        line.d,
        line.curve.breaks,
        least,
        tolerance
    );
}

/// A prism grown by a distance, sewn from two canals of as many control points each.
BRep sewn_prism_grown(const Prism& prism, const Parallel& line, double tolerance) {

    CanalRing bot = cap_ring(
        prism,
        line,
        false,
        16,
        tolerance
    );
    CanalRing top = cap_ring(
        prism,
        line,
        true,
        16,
        tolerance
    );

    for (size_t i = 0; i < bot.rail1.size(); ++i) {
        const int below = bot.rail1[i].cv_count();
        const int above = top.rail1[i].cv_count();

        if (below == above)
            continue;

        bot = cap_ring(
            prism,
            line,
            false,
            std::max(below, above) - 3,
            tolerance
        );
        top = cap_ring(
            prism,
            line,
            true,
            std::max(below, above) - 3,
            tolerance
        );
        break;
    }

    return canal_cylinder(bot, top, tolerance);
}

/// A prism on the parallel of an outline with the wedges beyond both rims cut off.
BRep cut_prism_grown(const Prism& prism, const Parallel& line, double tolerance) {

    const Stretch2D& st = line.curve;
    const Vector& up = prism.swept.up;
    std::vector<double> cuts = {st.start};
    cut_at_breaks(
        cuts,
        st.breaks,
        0.0,
        st.start + prism.period,
        1e-9 * prism.period
    );

    if (cuts.size() == 1)
        cuts.push_back(st.start + 0.5 * prism.period);

    cuts.push_back(st.start + prism.period);
    std::vector<Curve> loop;

    for (size_t i = 0; i + 1 < cuts.size(); ++i)
        loop.push_back(fit_parallel_3d(
            LiftedParallel(line),
            {cuts[i], cuts[i + 1]},
            false,
            0.1 * tolerance
        ));

    const Vector way = up * (prism.hi - prism.lo + 2.0 * line.d);
    BRep res = brep_sweep::extrude(brep_sweep::face(loop, {}, tolerance), way, tolerance);

    for (int cap = 0; cap < 2; ++cap) {
        double height;

        if (cap)
            height = prism.hi;
        else
            height = prism.lo;

        double sign;

        if (cap)
            sign = 1.0;
        else
            sign = -1.0;

        const RimPath path(line, prism.base + up * height, up * sign);
        const BRep wedge = canal_wedge(
            path,
            {st.start, st.end},
            line.d,
            st.breaks,
            tolerance
        );
        res = bop_op(res, wedge, bop::Operation::Difference);
    }

    return res;
}

/// A prism on a closed curve grown by a distance, its rims rounded.
BRep extruded_prism_grown(const BRep& s, double d, double tolerance) {

    require(d > 0.0 && s.face_count() == 3, "Not a 3-face extruded prism");
    const Prism prism = prism_of(s);
    require(prism.hi - prism.lo > tolerance, "Zero-height prism");
    const Stretch2D st = prism_outline(prism, prism.lo - d);
    const Sample inside = need_sample(s, prism.wall, "Extrusion wall has no interior");
    const Parallel line{st, extruded_side(prism.swept.curve, st.frame, inside), d};
    require(line.cusps().empty(), "Extrusion parallel has cusps");
    const std::vector<std::vector<Range>> loops = parallel_trimmed(line);
    require(loops.size() == 1 && loops[0].size() == 1, "Extrusion parallel self-intersects");
    const double left = std::abs((loops[0][0].to - loops[0][0].from) - prism.period);
    require(left <= 1e-7 * prism.period, "Extrusion parallel self-intersects");

    try {
        return sewn_prism_grown(prism, line, tolerance);
    } catch (const std::exception&) {
        return cut_prism_grown(prism, line, tolerance);
    }
}

/// The curves along a chain of a parallel's pieces, parted at the outline's breaks.
std::vector<Curve> chain_curves(
    const Parallel& line,
    const std::vector<Range>& chain,
    double period,
    double tolerance
) {

    std::vector<Curve> loop;

    for (const Range& r : chain) {
        std::vector<double> cuts = {r.from};

        for (int turns = -1; turns <= 1; ++turns)
            cut_at_breaks(
                cuts,
                line.curve.breaks,
                turns * period,
                r.to,
                1e-9 * period
            );

        if (cuts.size() == 1 && chain.size() == 1)
            cuts.push_back(0.5 * (r.from + r.to));

        cuts.push_back(r.to);

        for (size_t i = 0; i + 1 < cuts.size(); ++i)
            loop.push_back(fit_parallel_3d(
                LiftedParallel(line),
                {cuts[i], cuts[i + 1]},
                false,
                0.05 * tolerance
            ));
    }

    return loop;
}

/// A prism on a closed curve worn down by a distance.
BRep extruded_prism_shrunk(const BRep& s, double by, double tolerance) {

    const double t = -by;
    require(t > 0.0 && s.face_count() == 3, "Not a 3-face extruded prism");
    const Prism prism = prism_of(s);
    const Vector& up = prism.swept.up;
    const double height = prism.hi - prism.lo - 2.0 * t;
    require(height > 2.0 * tolerance, "Shrunk prism height vanishes");
    const Stretch2D st = prism_outline(prism, prism.lo + t);
    const Sample inside = need_sample(s, prism.wall, "Extrusion wall has no interior");
    const Parallel line{st, -extruded_side(prism.swept.curve, st.frame, inside), t};
    const std::vector<std::vector<Range>> loops = parallel_trimmed(line);
    require(!loops.empty(), "Extrusion prism shrunk to empty");
    const brep_classify::Solid classified(s, false);
    std::vector<BRep> parts;

    for (const std::vector<Range>& chain : loops) {
        const double middle = 0.5 * (chain[0].from + chain[0].to);
        const Point within = st.frame.lift(line.at(middle)) + up * (0.5 * height);

        if (brep_classify::point(classified, within, tolerance) != brep_classify::State::Inside)
            continue;

        const BRep profile = brep_sweep::face(
            chain_curves(
                line,
                chain,
                prism.period,
                tolerance
            ),
            {},
            tolerance
        );
        parts.push_back(brep_sweep::extrude(profile, up * height, tolerance));
    }

    require(!parts.empty(), "Extrusion prism shrunk to empty");

    return union_all(std::move(parts));
}

// ═══════════════════════════════════════════════════════════════════════════
// Cylinders between leaning planes
// ═══════════════════════════════════════════════════════════════════════════
/// The way of a ball along the ellipse where a plane cuts a cylinder.
struct EllipsePath : BallPath {
    Point origin; // A point of the cylinder's axis.
    Vector axis; // Direction of the axis.
    Vector ex; // First direction square to it.
    Vector ey; // Second direction square to it.
    double radius; // Radius of the cylinder.
    Sample plane; // A point of the plane and its normal.
    double lean; // Cosine between the axis and the normal.

    EllipsePath(const Surface& cylinder, const Sample& plane)
        : origin(cylinder.origin()),
        axis(cylinder.z().normalized()),
        ex(cylinder.x().normalized()),
        ey(axis.cross(ex).normalized()),
        radius(cylinder.radius()),
        plane(plane),
        lean(axis.dot(plane.out)) {
    }

    /// The way out of the cylinder at an angle.
    Vector out(double angle) const {
        return ex * std::cos(angle) + ey * std::sin(angle);
    }

    /// Height of the plane along the cylinder at an angle.
    double height(double angle) const {
        return (plane.at - origin - out(angle) * radius).dot(plane.out) / lean;
    }

    BallStand at(double angle) const override {

        const Vector er = out(angle);

        return {origin + er * radius + axis * height(angle), plane.out, er};
    }
};

/// A cylinder's face and its two caps.
struct CappedCylinder {
    int wall = -1; // The cylinder's face.
    std::vector<int> planes; // The flat faces.
};

/// The faces of a cylinder between two planes; throws for another solid.
CappedCylinder capped_cylinder(const BRep& s) {

    CappedCylinder found;

    for (int f = 0; f < 3; ++f) {
        const Surface::Kind kind = recognized_face_surface(s, f).kind();

        if (kind == Surface::Kind::Plane)
            found.planes.push_back(f);
        else if (kind == Surface::Kind::Cylinder && found.wall < 0)
            found.wall = f;
    }

    require(found.wall >= 0 && found.planes.size() == 2, "Not a cylinder between two planes");

    return found;
}

/// The lower and the upper rim of a cylinder between two planes; throws for another solid.
std::vector<EllipsePath> cylinder_rims(const BRep& s, double tolerance) {

    const CappedCylinder faces = capped_cylinder(s);
    const Surface cyl = recognized_face_surface(s, faces.wall);
    const Sample side = need_sample(s, faces.wall, "Cylinder has no sample");
    require(
        side.out.dot(off_axis(side.at, cyl.origin(), cyl.z().normalized())) > 0.0,
        "Inner cylinder"
    );
    std::vector<EllipsePath> rims;

    for (int f : faces.planes) {
        rims.push_back(EllipsePath(cyl, need_sample(s, f, "Plane has no sample")));
        require(std::abs(rims.back().lean) > 1e-5, "Plane parallel to cylinder axis");
    }

    if (rims[0].lean > 0.0 && rims[1].lean < 0.0)
        std::swap(rims[0], rims[1]);

    require(rims[0].lean < 0.0 && rims[1].lean > 0.0, "Cylinder planes face the same way");

    for (int k = 0; k < 32; ++k) {
        const double angle = tau * k / 32.0;
        require(
            rims[1].height(angle) > rims[0].height(angle) + 10.0 * tolerance,
            "Cylinder planes cross inside cylinder"
        );
    }

    return rims;
}

/// A cylinder between two leaning planes grown by a distance, its rims rounded.
BRep oblique_cylinder_grown(const BRep& s, double d, double tolerance) {

    require(d > 0.0 && s.face_count() == 3, "Not a 3-face cylinder");
    const std::vector<EllipsePath> rims = cylinder_rims(s, tolerance);
    const Range round{0.0, tau};
    int most = 16;
    CanalRing bot = canal_ring(
        rims[0],
        round,
        d,
        {pi},
        most,
        tolerance
    );
    CanalRing top = canal_ring(
        rims[1],
        round,
        d,
        {pi},
        most,
        tolerance
    );

    for (size_t i = 0; i < bot.rail1.size(); ++i)
        most = std::max({most, bot.rail1[i].cv_count() - 3, top.rail1[i].cv_count() - 3});

    if (bot.rail1[0].cv_count() - 3 != most || top.rail1[0].cv_count() - 3 != most) {
        bot = canal_ring(
            rims[0],
            round,
            d,
            {pi},
            most,
            tolerance
        );
        top = canal_ring(
            rims[1],
            round,
            d,
            {pi},
            most,
            tolerance
        );
    }

    return canal_cylinder(bot, top, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Solids of one meridian
// ═══════════════════════════════════════════════════════════════════════════
/// The parallel of a meridian from pole to pole, its ends held on the axis.
struct PoleParallel : SpaceCurve {
    const Parallel& line; // The parallel.
    double start; // Height of its first point along the axis.
    double end; // Height of its last point.

    explicit PoleParallel(const Parallel& line)
        : line(line),
        start(line.at(line.curve.start).y),
        end(line.at(line.curve.end).y) {
    }

    /// The point of the axis at a height.
    Point pole(double height) const {
        return line.curve.frame.o + line.curve.frame.y * height;
    }

    Point at(double v) const override {

        if (v <= line.curve.start + 1e-15)
            return pole(start);

        if (v >= line.curve.end - 1e-15)
            return pole(end);

        const Vec2 q = line.at(v);

        return line.curve.frame.lift({std::max(0.0, q.x), q.y});
    }
};

/// Require every edge of a solid of one face to be its seam or a pole.
void check_only_seams(const BRep& s) {
    for (int e = 0; e < s.edge_count(); ++e) {
        if (s.m_edges[e].degenerated)
            continue;

        const std::vector<BRepRef> faces = s.edge_faces(e);
        require(
            faces.size() == 2 && faces[0].index == 0 && faces[1].index == 0,
            "1-face revolution has non-seam boundary"
        );
    }
}

/// Require a meridian's parallel to run from the axis to the axis and stay clear of it between.
void check_poles(const Parallel& line, double tolerance) {

    const Range range{line.curve.start, line.curve.end};
    const bool on = std::abs(line.at(range.from).x) <= 10.0 * tolerance &&
        std::abs(line.at(range.to).x) <= 10.0 * tolerance;
    require(on, "Revolution poles leave axis");

    for (int k = 1; k < 64; ++k)
        require(
            line.at(range.from + (range.to - range.from) * k / 64.0).x > tolerance,
            "Revolution meridian crosses axis"
        );
}

/// A solid whose one face a meridian from pole to pole sweeps, offset by a distance.
BRep closed_revolution_offset(const BRep& s, double distance, double tolerance) {

    require(s.face_count() == 1, "Not a 1-face revolution solid");
    const std::optional<Revolved> swept = detect_revolution(stored_surface(s, 0));
    require(swept.has_value(), "Not a surface of revolution");
    check_only_seams(s);
    const Curve& meridian = swept->meridian;
    const std::pair<double, double> v = meridian.domain();

    for (double end : {v.first, v.second}) {
        const double rho = off_axis(meridian.point_at(end), swept->origin, swept->axis).magnitude();
        require(rho <= 10.0 * tolerance, "Revolution meridian does not end on axis");
    }

    const Vector widest = widest_out(
        meridian,
        {v.first, v.second},
        swept->origin,
        swept->axis
    );
    require(widest.magnitude() > tolerance, "Degenerate meridian");
    const Frame2 frame{swept->origin, widest.normalized(), swept->axis};
    const Sample inside = need_sample(s, 0, "Revolution has no interior sample");
    const double side = revolved_side(meridian, frame, inside) * sign_of(distance);
    const Stretch2D st{meridian, frame, v.first, v.second, false, span_breaks(meridian)};
    const Parallel line{st, side, std::abs(distance)};
    require(line.cusps().empty(), "Revolution meridian parallel has cusps");
    check_poles(line, tolerance);
    std::vector<double> cuts = {v.first};
    cut_at_breaks(
        cuts,
        st.breaks,
        0.0,
        v.second,
        1e-9 * (v.second - v.first)
    );
    cuts.push_back(v.second);
    const PoleParallel moved(line);
    std::vector<Curve> loop;

    for (size_t i = 0; i + 1 < cuts.size(); ++i)
        loop.push_back(fit_parallel_3d(
            moved,
            {cuts[i], cuts[i + 1]},
            false,
            0.1 * tolerance
        ));

    loop.push_back(Curve::line(moved.pole(moved.end), moved.pole(moved.start)));

    return turned(
        loop,
        swept->origin,
        swept->axis,
        tau,
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Lines and arcs in a plane
// ═══════════════════════════════════════════════════════════════════════════
/// A line or an arc in a plane.
struct Seg2 {
    bool arc = false; // Whether it is an arc.
    Vec2 a = {}; // First point.
    Vec2 b = {}; // Last point.
    Vec2 c = {}; // Centre of an arc.
    double r = 0.0; // Radius of an arc.
    double a0 = 0.0; // Angle where an arc starts.
    double sw = 0.0; // Angle an arc turns through, below zero clockwise.

    /// Point at a fraction.
    Vec2 eval(double t) const {

        if (!arc)
            return a + (b - a) * t;

        return polar(c, r, a0 + sw * t);
    }

    /// Unit normal to the right at a fraction.
    Vec2 right_normal(double t) const {

        if (!arc) {
            const Vec2 d = b - a;
            const double length = std::max(d.norm(), 1e-30);

            return {d.y / length, -d.x / length};
        }

        const double angle = a0 + sw * t;
        const Vec2 out{std::cos(angle), std::sin(angle)};

        if (sw > 0.0)
            return out;

        return out * -1.0;
    }

    /// The part between two fractions.
    Seg2 sub(double t0, double t1) const {

        if (!arc)
            return {false, eval(t0), eval(t1)};

        return {true, eval(t0), eval(t1), c, r, a0 + sw * t0, sw * (t1 - t0)};
    }

    /// Length.
    double len() const {

        if (arc)
            return r * std::abs(sw);

        return a.dist(b);
    }

    /// How far on from its start an arc passes an angle, the way it turns.
    double onward(double angle) const {

        if (sw > 0.0)
            return rem_euclid(angle - a0, tau);

        return rem_euclid(a0 - angle, tau);
    }

    /// Distance of a point.
    double distance(const Vec2& q) const {

        if (!arc) {
            const Vec2 d = b - a;
            const double length2 = d.dot(d);

            if (length2 <= 1e-24)
                return q.dist(a);

            return q.dist(a + d * std::clamp((q - a).dot(d) / length2, 0.0, 1.0));
        }

        if (onward(angle_about(c, q)) <= std::abs(sw))
            return std::abs(q.dist(c) - r);

        return std::min(q.dist(a), q.dist(b));
    }

    /// The fraction at which a point lies on the line, or none.
    std::optional<double> line_fraction(const Vec2& p, double eps) const {

        const Vec2 dv = b - a;
        const double length2 = dv.dot(dv);

        if (length2 <= 1e-24)
            return {};

        const double length = std::sqrt(length2);
        const double t = (p - a).dot(dv) / length2;

        if (t < -eps / length || t > 1.0 + eps / length)
            return {};

        return std::clamp(t, 0.0, 1.0);
    }

    /// The fraction at which a point lies on the arc, or none.
    std::optional<double> arc_fraction(const Vec2& p, double eps) const {

        if (std::abs(p.dist(c) - r) > eps)
            return {};

        double delta = onward(angle_about(c, p));
        const double span = std::abs(sw);
        const double slack = eps / std::max(r, 1e-12);

        if (delta > span + slack) {
            if (tau - delta > slack)
                return {};

            delta = 0.0;
        }

        return std::clamp(delta / span, 0.0, 1.0);
    }

    /// The fraction at which a point lies on it within a distance, or none.
    std::optional<double> fraction(const Vec2& p, double eps) const {

        std::optional<double> t;

        if (arc)
            t = arc_fraction(p, eps);
        else
            t = line_fraction(p, eps);

        if (t && eval(*t).dist(p) <= eps)
            return t;

        return {};
    }
};

/// Add a segment, an arc of more than half a turn in two parts.
void push_split(std::vector<Seg2>& to, const Seg2& s) {
    if (s.arc && std::abs(s.sw) > pi + 1e-9) {
        to.push_back(s.sub(0.0, 0.5));
        to.push_back(s.sub(0.5, 1.0));
    } else {
        to.push_back(s);
    }
}

/// Add where two lines cross.
void cross_lines(const Seg2& s1, const Seg2& s2, std::vector<Vec2>& pts) {

    const Vec2 d1 = s1.b - s1.a;
    const Vec2 d2 = s2.b - s2.a;
    const double den = d1.cross(d2);

    if (std::abs(den) > 1e-13 * d1.norm() * d2.norm())
        pts.push_back(s1.a + d1 * ((s2.a - s1.a).cross(d2) / den));
}

/// Add where a line meets an arc's circle.
void cross_line_circle(const Seg2& line, const Seg2& circle, std::vector<Vec2>& pts) {

    const Vec2 dv = line.b - line.a;
    const double length = dv.norm();

    if (length <= 1e-15)
        return;

    const Vec2 dir = dv * (1.0 / length);
    const Vec2 foot = line.a + dir * (circle.c - line.a).dot(dir);
    const double h2 = (foot - circle.c).dot(foot - circle.c);

    if (h2 <= circle.r * circle.r + 1e-8 * (1.0 + circle.r)) {
        const double off = std::sqrt(std::max(0.0, circle.r * circle.r - h2));
        pts.push_back(foot - dir * off);
        pts.push_back(foot + dir * off);
    }
}

/// Add where two arcs' circles meet.
void cross_circles(const Seg2& s1, const Seg2& s2, std::vector<Vec2>& pts) {

    const Vec2 dc = s2.c - s1.c;
    const double dist = dc.norm();

    if (!(dist > 1e-12 && dist <= s1.r + s2.r + 1e-8 &&
        dist + std::min(s1.r, s2.r) >= std::max(s1.r, s2.r) - 1e-8))
        return;

    const double x = (dist * dist + s1.r * s1.r - s2.r * s2.r) / (2.0 * dist);
    const double h = std::sqrt(std::max(0.0, s1.r * s1.r - x * x));
    const Vec2 ex = dc * (1.0 / dist);
    const Vec2 ey = ex.perp();
    pts.push_back(s1.c + ex * x + ey * h);
    pts.push_back(s1.c + ex * x - ey * h);
}

/// The ends of two segments and where their lines and circles meet.
std::vector<Vec2> meetings(const Seg2& s1, const Seg2& s2) {

    std::vector<Vec2> pts = {s1.a, s1.b, s2.a, s2.b};

    if (!s1.arc && !s2.arc)
        cross_lines(s1, s2, pts);
    else if (!s1.arc)
        cross_line_circle(s1, s2, pts);
    else if (!s2.arc)
        cross_line_circle(s2, s1, pts);
    else
        cross_circles(s1, s2, pts);

    return pts;
}

/// The arc between two points about a centre that passes the side of a third.
Seg2 arc_past(
    const Vec2& a,
    const Vec2& b,
    const Vec2& c,
    double r,
    const Vec2& past
) {

    const double start = angle_about(c, a);
    const double whole = rem_euclid(angle_about(c, b) - start, tau);
    double sweep;

    if (rem_euclid(angle_about(c, past) - start, tau) < whole)
        sweep = whole;
    else
        sweep = -(tau - whole);

    return {true, a, b, c, r, start, sweep};
}

/// The offset of a closed outline of lines and arcs in a plane.
struct Offset2D {
    const std::vector<Seg2>& outline; // The outline.
    double by; // The distance, below zero inwards.
    double tolerance; // Modelling tolerance.
    double d; // Size of the distance.
    double hit; // How near a point counts as on a segment.
    std::vector<Seg2> cands = {}; // Offsets of the segments and circles about the corners.
    std::vector<std::vector<double>> splits = {}; // Fractions at which each is cut.
    std::vector<Seg2> kept = {}; // The parts that bound the offset.

    Offset2D(const std::vector<Seg2>& outline, double by, double tolerance)
        : outline(outline),
        by(by),
        tolerance(tolerance),
        d(std::abs(by)),
        hit(std::max(5.0 * tolerance, 1e-7 * (1.0 + d))) {

        add_candidates();
        splits.assign(cands.size(), {0.0, 1.0});
    }

    /// Distance of a point to the outline.
    double distance(const Vec2& q) const {

        double best = 1e300;

        for (const Seg2& s : outline)
            best = std::min(best, s.distance(q));

        return best;
    }

    /// Angle the outline turns about a point.
    double winding(const Vec2& q) const {

        double wind = 0.0;

        for (const Seg2& s : outline) {
            int count;

            if (s.arc)
                count = 16;
            else
                count = 1;

            for (int k = 0; k < count; ++k) {
                const Vec2 u = s.eval(double(k) / count) - q;
                const Vec2 v = s.eval(double(k + 1) / count) - q;
                wind += std::atan2(u.cross(v), u.dot(v));
            }
        }

        return wind;
    }

    /// Add the offset of a segment, unless its radius is used up.
    void add_offset(const Seg2& s) {

        if (!s.arc) {
            const Vec2 n = s.right_normal(0.5);
            cands.push_back({false, s.a + n * by, s.b + n * by});

            return;
        }

        double r;

        if (s.sw > 0.0)
            r = s.r + by;
        else
            r = s.r - by;

        if (!(r > 10.0 * tolerance))
            return;

        const Vec2 from{std::cos(s.a0), std::sin(s.a0)};
        const Vec2 to{std::cos(s.a0 + s.sw), std::sin(s.a0 + s.sw)};
        push_split(cands, {true, s.c + from * r, s.c + to * r, s.c, r, s.a0, s.sw});
    }

    /// Whether a point is among some already.
    bool is_known(const std::vector<Vec2>& known, const Vec2& v) const {

        for (const Vec2& w : known)
            if (w.dist(v) <= 10.0 * tolerance)
                return true;

        return false;
    }

    /// Add the offsets of all segments and two half circles about every corner.
    void add_candidates() {

        std::vector<Vec2> corners;

        for (const Seg2& s : outline) {
            for (const Vec2& v : {s.a, s.b})
                if (!is_known(corners, v))
                    corners.push_back(v);

            add_offset(s);
        }

        double half;

        if (by > 0.0)
            half = pi;
        else
            half = -pi;

        for (const Vec2& v : corners) {
            const Vec2 right{v.x + d, v.y};
            const Vec2 left{v.x - d, v.y};
            cands.push_back({true, right, left, v, d, 0.0, half});
            cands.push_back({true, left, right, v, d, pi, half});
        }
    }

    /// Cut the candidates where they meet.
    void cut() {
        for (size_t i = 0; i < cands.size(); ++i)
            for (size_t j = i + 1; j < cands.size(); ++j)
                for (const Vec2& p : meetings(cands[i], cands[j])) {
                    const std::optional<double> ti = cands[i].fraction(p, hit);

                    if (!ti)
                        continue;

                    const std::optional<double> tj = cands[j].fraction(p, hit);

                    if (!tj)
                        continue;

                    splits[i].push_back(*ti);
                    splits[j].push_back(*tj);
                }
    }

    /// Whether a part lies on one that is kept.
    bool is_kept(const Seg2& part, const Vec2& middle) const {

        const double reach = 10.0 * tolerance;

        for (const Seg2& o : kept)
            if (o.a.dist(part.a) <= reach && o.b.dist(part.b) <= reach &&
                o.eval(0.5).dist(middle) <= reach)
                return true;

        return false;
    }

    /// The parts of a candidate between its cuts that are longer than two tolerances.
    std::vector<Seg2> parts(size_t i) {

        std::vector<double>& ts = splits[i];
        std::sort(ts.begin(), ts.end());
        std::vector<Seg2> out;

        for (size_t k = 0; k + 1 < ts.size(); ++k) {
            if (ts[k + 1] - ts[k] <= 1e-9)
                continue;

            const Seg2 part = cands[i].sub(ts[k], ts[k + 1]);

            if (!(part.len() <= 2.0 * tolerance))
                out.push_back(part);
        }

        return out;
    }

    /// The parts kept from one on, joined end to start until they close.
    std::vector<Seg2> cycle(size_t start, std::vector<bool>& used, std::string_view why) const {

        const double join = std::max(20.0 * tolerance, 5.0 * hit);
        std::vector<Seg2> loop = {kept[start]};
        used[start] = true;

        while (loop.back().b.dist(loop.front().a) > join) {
            size_t best = kept.size();
            double nearest = join;

            for (size_t j = 0; j < kept.size(); ++j)
                if (!used[j] && loop.back().b.dist(kept[j].a) <= nearest) {
                    nearest = loop.back().b.dist(kept[j].a);
                    best = j;
                }

            require(best < kept.size(), why);
            used[best] = true;
            loop.push_back(kept[best]);
        }

        return loop;
    }

    /// All closed loops of the kept parts.
    std::vector<std::vector<Seg2>> cycles(std::string_view why) const {

        std::vector<bool> used(kept.size(), false);
        std::vector<std::vector<Seg2>> loops;

        for (size_t start = 0; start < kept.size(); ++start)
            if (!used[start])
                loops.push_back(cycle(start, used, why));

        return loops;
    }
};

/// A line or an arc carried from a frame's plane into space.
Curve lifted(const Seg2& s, const Frame2& frame) {

    if (!s.arc)
        return Curve::line(frame.lift(s.a), frame.lift(s.b));

    return brep_sweep::arc(frame.lift(s.a), frame.lift(s.eval(0.5)), frame.lift(s.b));
}

// ═══════════════════════════════════════════════════════════════════════════
// Solids turned about an axis
// ═══════════════════════════════════════════════════════════════════════════
/// An end of a face's meridian: a circle shared with the next face, or a point of the axis.
struct BandEnd {
    int ring = -1; // The circle's edge, or -1.
    Vec2 pt = {}; // The point of the axis.

    bool operator==(const BandEnd& o) const {
        return ring == o.ring && (ring >= 0 || pt.dist(o.pt) <= 1e-7);
    }
};

/// The circle or the axis point where a face's meridian starts and ends.
struct Band {
    BandEnd first; // One end.
    BandEnd last; // The other; a point of the axis is always here.

    /// The end across from one.
    BandEnd across(const BandEnd& from) const {

        if (first == from)
            return last;

        return first;
    }
};

/// A solid whose every face turns about one axis.
struct TurnedBody {
    const BRep& s; // The solid.
    double tolerance; // Modelling tolerance.
    Frame2 frame = {}; // The meridian's plane: a point of the axis, the way out, the axis.
    std::vector<Band> bands = {}; // Ends of every face's meridian.
    std::vector<int> caps = {}; // Faces that reach the axis.

    /// Height along the axis.
    double height(const Point& p) const {
        return (p - frame.o).dot(frame.y);
    }

    /// Coordinates of a point in its meridian.
    Vec2 meridian_point(const Point& p) const {
        return {off_axis(p, frame.o, frame.y).magnitude(), height(p)};
    }

    /// Whether a direction lies along the axis.
    bool upright(const Vector& z) const {
        return along_one_line(z, frame.y);
    }

    /// Whether a point lies near the axis.
    bool centred(const Point& p) const {
        return on_axis(
            p,
            frame.o,
            frame.y,
            10.0 * tolerance
        );
    }

    /// Set the axis from the first closed circle between two faces.
    void find_axis() {

        for (int e = 0; e < s.edge_count(); ++e) {
            const BRepEdge& edge = s.m_edges[e];

            if (is_pole(edge) || edge.start_vertex != edge.end_vertex)
                continue;

            const Curve c = recognized_edge_curve(s, e);

            if (c.kind() == Curve::Kind::Circle && c.is_closed() &&
                joins_two_faces(s.edge_faces(e))) {
                frame = {c.origin(), c.x().normalized(), c.z().normalized()};

                return;
            }
        }

        throw std::runtime_error("No coaxial circle ring");
    }

    /// Whether an edge is a circle about the axis.
    bool is_ring(int e) const {

        const Curve c = recognized_edge_curve(s, e);
        const BRepEdge& edge = s.m_edges[e];

        return c.kind() == Curve::Kind::Circle && edge.start_vertex == edge.end_vertex &&
            upright(c.z()) && centred(c.origin());
    }

    /// Collect the circles and the poles that bound a face.
    void read_face(int f, std::vector<int>& rings, std::vector<Vec2>& poles) const {
        for (const BRepRef& u : face_uses(s, f)) {
            const int e = u.index;

            if (s.m_edges[e].degenerated) {
                const Vec2 pole = meridian_point(s.m_vertices[s.m_edges[e].start_vertex].point);
                bool known = false;

                for (const Vec2& q : poles)
                    known = known || q.dist(pole) <= 10.0 * tolerance;

                if (!known)
                    poles.push_back(pole);

                continue;
            }

            const std::vector<BRepRef> faces = s.edge_faces(e);
            require(faces.size() == 2, "Non-manifold edge");

            if (faces[0].index == f && faces[1].index == f)
                continue;

            require(is_ring(e), "Non-coaxial edge");

            if (std::find(rings.begin(), rings.end(), e) == rings.end())
                rings.push_back(e);
        }
    }

    /// The ends of a face's meridian.
    Band band_of(int f) const {

        const Surface sf = recognized_face_surface(s, f);
        std::vector<int> rings;
        std::vector<Vec2> poles;
        read_face(f, rings, poles);

        if (rings.size() == 2 && poles.empty())
            return {{rings[0], {}}, {rings[1], {}}};

        if (rings.size() == 1 && poles.empty() && sf.kind() == Surface::Kind::Plane &&
            upright(sf.z()))
            return {{rings[0], {}}, {-1, {0.0, height(sf.origin())}}};

        const bool tipped = sf.kind() == Surface::Kind::Cone || sf.kind() == Surface::Kind::Sphere;

        if (rings.size() == 1 && poles.size() == 1 && tipped && poles[0].x <= 10.0 * tolerance)
            return {{rings[0], {}}, {-1, {0.0, poles[0].y}}};

        throw std::runtime_error("Face is not a turned band or cap");
    }

    /// Read the axis and the bands off the solid.
    void read() {

        find_axis();

        for (int f = 0; f < s.face_count(); ++f)
            bands.push_back(band_of(f));

        for (int f = 0; f < s.face_count(); ++f)
            if (bands[f].last.ring < 0)
                caps.push_back(f);
    }

    /// The point of a face's meridian at an end.
    Vec2 end_point(const BandEnd& end) const {

        if (end.ring < 0)
            return end.pt;

        const Curve c = recognized_edge_curve(s, end.ring);

        return {c.radius(), height(c.origin())};
    }

    /// Whether the meridian of a surface is a straight line.
    bool is_straight(const Surface& sf) const {

        const bool side = sf.kind() == Surface::Kind::Cylinder || sf.kind() == Surface::Kind::Cone;

        return upright(sf.z()) &&
            (sf.kind() == Surface::Kind::Plane || (side && centred(sf.origin())));
    }

    /// The circle of a sphere's or a torus's meridian, as an arc of no length.
    Seg2 circle_of(const Surface& sf) const {

        Seg2 circle{true};

        if (sf.kind() == Surface::Kind::Sphere && centred(sf.origin())) {
            circle.c = {0.0, height(sf.origin())};
            circle.r = sf.radius();

            return circle;
        }

        const bool ring = sf.kind() == Surface::Kind::Torus && upright(sf.z()) &&
            centred(sf.origin());
        require(ring, "Unsupported turned surface");
        circle.c = {sf.radius(), height(sf.origin())};
        circle.r = sf.minor();

        return circle;
    }

    /// The face beyond an end of a face.
    int next_face(int f, const BandEnd& to) const {
        return face_beside(s.edge_faces(to.ring), f);
    }
};

/// Require a solid of one shell.
void require_single_shell(const BRep& s, bool by_ok) {
    require(
        by_ok && s.solid_count() == 1 && s.m_solids[0].shells.size() == 1,
        "Not a single-shell solid"
    );
}

/// A segment of a meridian and the ends of the face it belongs to.
struct MeridianStep {
    Seg2 seg; // The segment.
    BandEnd from; // Where it starts.
    BandEnd to; // Where it ends.
};

/// A convex turned solid grown by a distance, its rims rounded.
struct ConvexTurned {
    TurnedBody body; // The solid.
    double d; // The distance.
    std::vector<Curve> loop = {}; // The grown meridian.

    /// The way out of a face at a point of its meridian.
    Vec2 normal(int f, const Vec2& m) const {

        const Vector n = face_outward_at(body.s, f, body.frame.lift(m));

        return {n.dot(body.frame.x), n.dot(body.frame.y)};
    }

    /// The meridian of a face between two points; throws where it does not bulge out.
    Seg2 piece(int f, const Vec2& a, const Vec2& b) const {

        const double tolerance = body.tolerance;
        const Surface sf = recognized_face_surface(body.s, f);

        if (body.is_straight(sf)) {
            const double len = a.dist(b);
            require(len > tolerance, "Zero-length meridian line");
            const Vec2 t = (b - a) * (1.0 / len);
            require(
                normal(f, (a + b) * 0.5).dot({t.y, -t.x}) >= 1.0 - 1e-6,
                "Meridian line normal on wrong side"
            );

            return {false, a, b};
        }

        const Seg2 circle = body.circle_of(sf);
        const bool ends = std::abs(a.dist(circle.c) - circle.r) <= 10.0 * tolerance &&
            std::abs(b.dist(circle.c) - circle.r) <= 10.0 * tolerance;
        require(ends, "Arc ends off circle");
        const double from = angle_about(circle.c, a);
        const double sweep = rem_euclid(angle_about(circle.c, b) - from, tau);
        require(sweep > 1e-6, "Zero-sweep meridian arc");
        const double middle = from + 0.5 * sweep;
        const Vec2 out{std::cos(middle), std::sin(middle)};
        const Vec2 m = circle.c + out * circle.r;
        require(m.x > tolerance && normal(f, m).dot(out) >= 1.0 - 1e-6, "Non-convex meridian arc");

        return {true, a, b, circle.c, circle.r, from, sweep};
    }

    /// The meridian from one cap to the other.
    std::vector<MeridianStep> walk(int f) const {

        std::vector<MeridianStep> out;
        BandEnd from = body.bands[f].last;

        for (int count = 0; count < body.s.face_count(); ++count) {
            const BandEnd to = body.bands[f].across(from);
            out.push_back({piece(f, body.end_point(from), body.end_point(to)), from, to});

            if (to.ring < 0)
                break;

            f = body.next_face(f, to);
            from = to;
        }

        const bool whole = out.size() == body.bands.size() && out.back().to.ring < 0;
        require(whole, "Disconnected meridian");

        return out;
    }

    /// The meridian from either cap, whichever goes the right way round.
    std::vector<MeridianStep> chain() const {
        try {
            return walk(body.caps[0]);
        } catch (const std::exception&) {
            return walk(body.caps[1]);
        }
    }

    /// Add an arc about a point where it is long enough to see.
    void add_arc(
        const Vec2& centre,
        double radius,
        double from,
        double sweep
    ) {

        const Point start = body.frame.lift(polar(centre, radius, from));
        const Point end = body.frame.lift(polar(centre, radius, from + sweep));
        loop.push_back(
            brep_sweep::arc(start, body.frame.lift(polar(centre, radius, from + 0.5 * sweep)), end)
        );
    }

    /// Add a segment moved out, its normal at an angle.
    void add_moved(const Seg2& s, double angle) {

        if (s.arc) {
            add_arc(
                s.c,
                s.r + d,
                s.a0,
                s.sw
            );

            return;
        }

        const Vec2 off{std::cos(angle) * d, std::sin(angle) * d};
        loop.push_back(Curve::line(body.frame.lift(s.a + off), body.frame.lift(s.b + off)));
    }

    /// The angles of the normal at a segment's start and end.
    static Range normal_angles(const Seg2& s) {

        if (s.arc)
            return {s.a0, s.a0 + s.sw};

        const Vec2 t = s.b - s.a;
        const double n = std::atan2(t.y, t.x) - 0.5 * pi;

        return {n, n};
    }

    /// Close the meridian over the axis.
    void close(const Vec2& start, const Vec2& end, double normal) {

        require(normal <= 0.5 * pi + 1e-6, "Meridian meets axis outward of square");

        if ((0.5 * pi - normal) * d > 0.1 * body.tolerance)
            add_arc(
                end,
                d,
                normal,
                0.5 * pi - normal
            );

        loop.push_back(
            Curve::line(body.frame.lift({0.0, end.y + d}), body.frame.lift({0.0, start.y - d}))
        );
    }

    /// The grown solid.
    BRep build() {

        const std::vector<MeridianStep> steps = chain();
        const double seen = 0.1 * body.tolerance;
        double normal = normal_angles(steps[0].seg).from;
        require(normal >= -0.5 * pi - 1e-6, "Meridian leaves axis outward of square");
        const Vec2 start = steps[0].from.pt;

        if ((normal + 0.5 * pi) * d > seen)
            add_arc(
                start,
                d,
                -0.5 * pi,
                normal + 0.5 * pi
            );

        for (size_t k = 0; k < steps.size(); ++k) {
            const Range angles = normal_angles(steps[k].seg);

            if (k > 0) {
                const double turn = rem_euclid(angles.from - normal + pi, tau) - pi;
                require(turn >= -1e-6, "Non-convex turned transition");

                if (turn * d > seen)
                    add_arc(
                        body.end_point(steps[k - 1].to),
                        d,
                        normal,
                        turn
                    );

                normal += turn;
            }

            normal += angles.to - angles.from;
            add_moved(steps[k].seg, angles.from);
        }

        close(start, steps.back().to.pt, normal);

        return turned(
            loop,
            body.frame.o,
            body.frame.y,
            tau,
            body.tolerance
        );
    }
};

/// A convex solid turned about an axis grown by a distance.
BRep convex_turned_grown(const BRep& s, double d, double tolerance) {

    require_single_shell(s, d > 0.0);
    require(creases_of(s).concave.empty(), "Has concave edge");
    ConvexTurned grown{{s, tolerance}, d};
    grown.body.read();
    require(grown.body.caps.size() == 2, "Not two axis caps");

    return grown.build();
}

/// Any solid turned about an axis offset by a distance, in its meridian.
struct TurnedOffset {
    TurnedBody body; // The solid.
    double by; // The distance, below zero inwards.
    std::vector<Seg2> full = {}; // The meridian and its mirror image.
    std::vector<double> levels = {}; // Heights where the axis is cut.

    /// The meridian of a face between two points; throws where the solid is not on its left.
    Seg2 piece(int f, const Vec2& a, const Vec2& b) const {

        const double tolerance = body.tolerance;
        const Surface sf = recognized_face_surface(body.s, f);
        const Sample sample = need_sample(body.s, f, "Turned face has no sample");
        const Vector q = off_axis(sample.at, body.frame.o, body.frame.y);
        Vector away;

        if (q.magnitude() > 1e-12)
            away = q.normalized();
        else
            away = body.frame.x;

        const Vec2 out{sample.out.dot(away), sample.out.dot(body.frame.y)};
        const Vec2 inside{q.magnitude(), body.height(sample.at)};

        if (body.is_straight(sf)) {
            require(a.dist(b) > tolerance, "Zero-length meridian line");
            const Seg2 line{false, a, b};
            require(
                out.dot(line.right_normal(0.5)) >= 1.0 - 1e-4,
                "Meridian line normal misaligned"
            );

            return line;
        }

        const Seg2 circle = body.circle_of(sf);
        const bool ends = std::abs(a.dist(circle.c) - circle.r) <= 20.0 * tolerance &&
            std::abs(b.dist(circle.c) - circle.r) <= 20.0 * tolerance;
        require(ends, "Arc ends off circle");
        const double whole = rem_euclid(angle_about(circle.c, b) - angle_about(circle.c, a), tau);
        require(whole > 1e-6 && whole < tau - 1e-6, "Degenerate meridian arc");
        const Seg2 arc = arc_past(
            a,
            b,
            circle.c,
            circle.r,
            inside
        );
        const Vec2 radial{(inside.x - circle.c.x) / circle.r, (inside.y - circle.c.y) / circle.r};
        Vec2 right;

        if (arc.sw > 0.0)
            right = radial;
        else
            right = radial * -1.0;

        require(out.dot(right) >= 1.0 - 1e-4, "Meridian arc normal misaligned");

        return arc;
    }

    /// The whole meridian from an end of a face on.
    std::vector<Seg2> walk(int f, BandEnd from) const {

        std::vector<Seg2> out;
        const size_t count = body.bands.size();
        bool ended = false;

        while (!ended && out.size() < count) {
            const BandEnd to = body.bands[f].across(from);
            out.push_back(piece(f, body.end_point(from), body.end_point(to)));
            ended = to.ring < 0;

            if (!ended) {
                f = body.next_face(f, to);
                from = to;
            }
        }

        require(
            out.size() == count && (ended || body.caps.empty()),
            "Meridian walk wrong direction"
        );

        return out;
    }

    /// The whole meridian, walked the way that has the solid on its left.
    std::vector<Seg2> meridian() const {

        const bool capped = body.caps.size() == 2;
        int f0;

        if (capped)
            f0 = body.caps[0];
        else
            f0 = 0;

        int f1;

        if (capped)
            f1 = body.caps[1];
        else
            f1 = 0;

        BandEnd e0;

        if (capped)
            e0 = body.bands[f0].last;
        else
            e0 = body.bands[f0].first;

        try {
            return walk(f0, e0);
        } catch (const std::exception&) {
            return walk(f1, body.bands[f1].last);
        }
    }

    /// Lay the meridian and its mirror image across the axis end to end.
    void mirror() {

        const std::vector<Seg2> half = meridian();

        for (const Seg2& s : half)
            push_split(full, s);

        for (size_t k = half.size(); k > 0; --k) {
            const Seg2& s = half[k - 1];
            const Vec2 a{-s.b.x, s.b.y};
            const Vec2 b{-s.a.x, s.a.y};
            const Vec2 c{-s.c.x, s.c.y};

            if (s.arc)
                push_split(full, {true, a, b, c, s.r, angle_about(c, a), s.sw});
            else
                push_split(full, {false, a, b});
        }
    }

    /// The axis as a line past both ends of the solid.
    Seg2 axis_line() {

        double lo = 1e300;
        double hi = -1e300;

        for (const Seg2& s : full) {
            double reach;

            if (s.arc)
                reach = s.r;
            else
                reach = 0.0;

            double centre;

            if (s.arc)
                centre = s.c.y;
            else
                centre = s.a.y;

            lo = std::min({lo, s.a.y, s.b.y, centre - reach});
            hi = std::max({hi, s.a.y, s.b.y, centre + reach});
        }

        const double d = std::abs(by);
        levels = {lo - 2.0 * d - 1.0, hi + 2.0 * d + 1.0};

        return {false, {0.0, hi + 2.0 * d + 10.0}, {0.0, lo - 2.0 * d - 10.0}};
    }

    /// Cut the candidates where they meet the axis.
    void cut_at_axis(Offset2D& offset) {

        const Seg2 axis = axis_line();

        for (size_t i = 0; i < offset.cands.size(); ++i)
            for (const Vec2& p : meetings(offset.cands[i], axis)) {
                if (!(std::abs(p.x) <= offset.hit))
                    continue;

                const std::optional<double> t = offset.cands[i].fraction(p, offset.hit);

                if (t) {
                    offset.splits[i].push_back(*t);
                    levels.push_back(p.y);
                }
            }
    }

    /// Move an end near the axis onto it.
    void snap(Vec2& end) {

        if (!(std::abs(end.x) <= 5.0 * body.tolerance))
            return;

        end.x = 0.0;
        levels.push_back(end.y);
    }

    /// Whether a point lies within the solid's outline.
    static bool within(const Offset2D& offset, const Vec2& q) {
        return std::abs(offset.winding(q)) > pi;
    }

    /// Keep the parts beside the axis that bound the offset.
    void keep_parts(Offset2D& offset) {
        for (size_t i = 0; i < offset.cands.size(); ++i)
            for (Seg2 part : offset.parts(i)) {
                const Vec2 middle = part.eval(0.5);

                if (middle.x <= 5.0 * body.tolerance ||
                    offset.distance(middle) < offset.d - 5.0 * offset.hit)
                    continue;

                if (within(offset, middle) == (by > 0.0))
                    continue;

                snap(part.a);
                snap(part.b);

                if (!offset.is_kept(part, middle))
                    offset.kept.push_back(part);
            }
    }

    /// Whether a point of the axis lies within the offset.
    bool in_offset(const Offset2D& offset, const Vec2& q) const {

        const double away = offset.distance(q);
        const double slack = 5.0 * body.tolerance;

        if (by > 0.0)
            return !(away > slack) || within(offset, q) || away < offset.d - slack;

        return away > offset.d + slack && within(offset, q);
    }

    /// Keep the parts of the axis within the offset, from the top down.
    void keep_axis(Offset2D& offset) {

        std::sort(levels.begin(), levels.end(), std::greater<double>());
        std::vector<double> apart;

        for (double z : levels)
            if (apart.empty() || apart.back() - z > 5.0 * body.tolerance)
                apart.push_back(z);

        for (size_t k = 0; k + 1 < apart.size(); ++k)
            if (in_offset(offset, {0.0, 0.5 * (apart[k] + apart[k + 1])}))
                offset.kept.push_back({false, {0.0, apart[k]}, {0.0, apart[k + 1]}});
    }

    /// Whether a segment runs along the axis.
    static bool along_axis(const Seg2& s) {
        return !s.arc && s.a.x == 0.0 && s.b.x == 0.0;
    }

    /// Join the segments of a loop end to end; throws where the loop touches the axis in a point.
    void join(std::vector<Seg2>& loop) const {

        for (size_t k = 0; k < loop.size(); ++k) {
            Seg2& next = loop[(k + 1) % loop.size()];
            Vec2 shared = (loop[k].b + next.a) * 0.5;

            if (std::abs(shared.x) <= 10.0 * body.tolerance)
                shared.x = 0.0;

            loop[k].b = shared;
            next.a = shared;
        }

        for (size_t k = 0; k < loop.size(); ++k) {
            const bool pinched = loop[k].b.x == 0.0 && !along_axis(loop[k]) &&
                !along_axis(loop[(k + 1) % loop.size()]);
            require(!pinched, "Horn-torus axis pinch requires general path");
        }
    }

    /// The offset solid.
    BRep build() {

        mirror();
        Offset2D offset(full, by, body.tolerance);
        cut_at_axis(offset);
        offset.cut();
        keep_parts(offset);
        keep_axis(offset);
        require(!offset.kept.empty(), "Turned solid offset eroded completely");
        std::vector<BRep> parts;

        for (std::vector<Seg2>& loop : offset.cycles("Turned offset meridian loop did not close")) {
            join(loop);
            std::vector<Curve> curves;

            for (const Seg2& s : loop)
                curves.push_back(lifted(s, body.frame));

            parts.push_back(turned(
                curves,
                body.frame.o,
                body.frame.y,
                tau,
                body.tolerance
            ));
            require(parts.back().is_solid(), "Revolved turned offset component is not solid");
        }

        return union_all(std::move(parts));
    }
};

/// A solid turned about an axis offset by a distance either way.
BRep coaxial_turned_offset(const BRep& s, double by, double tolerance) {

    require_single_shell(s, by != 0.0);
    TurnedOffset offset{{s, tolerance}, by};
    offset.body.read();
    require(
        offset.body.caps.size() == 2 || offset.body.caps.empty(),
        "Unexpected turned axis cap count"
    );

    return offset.build();
}

// ═══════════════════════════════════════════════════════════════════════════
// Solids built face by face
// ═══════════════════════════════════════════════════════════════════════════

constexpr double quarter = 0.5 * std::numbers::pi;

/// A corner of a face's outline in the surface's parameters.
Point uv_point(double u, double v) {
    return Point(u, v, 0.0);
}

/// A use of an edge whose pcurve is a straight line between two points.
brep_make::Use straight_use(
    int edge,
    BRepOrientation way,
    const Point& from,
    const Point& to
) {
    return {edge, way, from, to, true};
}

/// A use of an edge whose pcurve is found from the surface.
brep_make::Use free_use(int edge, BRepOrientation way) {
    return {edge, way, {}, {}, false};
}

/// An edge as a face's outline runs along it.
struct Way {
    int edge; // The edge.
    bool ahead; // Whether it runs the edge's own way.
};

/// A vertex and its point.
struct Corner {
    int vertex = -1; // The vertex.
    Point p; // Its point.
};

/// A solid under construction.
struct Maker {
    double tolerance; // Modelling tolerance.
    BRep out = {}; // The solid.
    std::vector<BRepRef> faces = {}; // Its faces so far.

    /// Add a vertex.
    Corner corner(const Point& p) {
        return {out.add_vertex(p), p};
    }

    /// Add an edge along a curve.
    int edge(
        const Curve& c,
        double t0,
        double t1,
        int from,
        int to
    ) {

        BRepEdge ed;
        ed.curve_3d_index = out.add_curve_3d(c);
        ed.start_vertex = from;
        ed.end_vertex = to;
        ed.range = {t0, t1};
        ed.tolerance = tolerance;
        out.m_edges.push_back(ed);

        return static_cast<int>(out.m_edges.size()) - 1;
    }

    /// Add an edge along the line between two corners of a known distance.
    int line(const Corner& from, const Corner& to, double length) {
        return edge(
            Curve::line(from.p, to.p),
            0.0,
            length,
            from.vertex,
            to.vertex
        );
    }

    /// Add an edge along a circle from one angle to another.
    int circle(
        const Point& centre,
        const Vector& x,
        const Vector& y,
        double r,
        const Range& angles,
        int from,
        int to
    ) {
        return edge(
            Curve::circle(
                centre,
                x,
                y,
                r,
                angles.from,
                angles.to
            ),
            angles.from,
            angles.to,
            from,
            to
        );
    }

    /// Add an edge without a curve at a vertex.
    int pole(int vertex) {

        BRepEdge ed;
        ed.degenerated = true;
        ed.start_vertex = vertex;
        ed.end_vertex = vertex;
        ed.range = {0.0, tau};
        ed.tolerance = tolerance;
        out.m_edges.push_back(ed);

        return static_cast<int>(out.m_edges.size()) - 1;
    }

    /// Add a face with its loops.
    void face(const Surface& surface, const std::vector<std::vector<brep_make::Use>>& loops) {

        const int index = out.add_surface(surface);
        faces.push_back(
            brep_make::face(
                out,
                index,
                loops,
                tolerance
            )
        );
    }

    /// Add a face bounded by four edges that run straight from corner to corner.
    void quad(
        const Surface& surface,
        const std::array<Way, 4>& ways,
        const std::array<Point, 4>& corners
    ) {

        std::vector<brep_make::Use> loop;

        for (int k = 0; k < 4; ++k) {
            BRepOrientation way;

            if (ways[k].ahead)
                way = forward;
            else
                way = backward;

            loop.push_back({ways[k].edge, way, corners[k], corners[(k + 1) % 4], true});
        }

        face(surface, {loop});
    }

    /// Add a face on a surface that is there already.
    void face_on(int surface, const std::vector<brep_make::Use>& loop) {
        faces.push_back(
            brep_make::face(
                out,
                surface,
                {loop},
                tolerance
            )
        );
    }

    /// Add a sphere about a corner whose poles lie off the way it looks.
    int corner_sphere(const Point& centre, const Vector& middle, double r) {
        return out.add_surface(
            Surface::sphere(
                centre,
                square_to(middle),
                middle * -1.0,
                r
            )
        );
    }

    /// Parameters of a point on a surface.
    Point uv_on(int surface, const Point& p) const {

        const std::pair<double, double> uv = out.m_surfaces[surface].closest_parameters(p);

        return uv_point(uv.first, uv.second);
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Convex blocks with bores
// ═══════════════════════════════════════════════════════════════════════════
/// An end of a bore.
struct BoreEnd {
    int cap = -1; // The flat face it opens in or ends on.
    Point centre; // Centre of its rim.
    double height = 0.0; // Height along the bore's axis.
    Vector up; // The way out through the cap.
    bool floor = false; // Whether it ends there blind.
};

/// A cylinder cut into a block.
struct Bore {
    int wall = -1; // Its face.
    Surface cyl; // Its surface.
    std::array<BoreEnd, 2> ends = {}; // Its ends; the open one of a blind bore comes first.
    bool blind = false; // Whether it ends within the block.
};

/// The faces beside an edge: the one that runs along it and the one that runs back.
struct Sides {
    int ahead = -1; // The face that runs the edge's own way.
    int back = -1; // The face that runs against it.
};

/// The start and the end of a use of an edge.
Way way_along(const BRepRef& use, bool reversed) {
    return {use.index, (use.orientation == forward) != reversed};
}

/// The vertex from which an outline runs along an edge.
int start_vertex(const BRep& s, const Way& w) {

    if (w.ahead)
        return s.m_edges[w.edge].start_vertex;

    return s.m_edges[w.edge].end_vertex;
}

/// The uses of a loop's edges in the order that keeps the face on the left.
std::vector<Way> outline_ways(const BRep& s, int face, const BRepRef& wire) {

    const std::vector<BRepRef>& uses = s.m_wires[wire.index].edges;
    const bool reversed = brep_compose(s.face_orientation(face), wire.orientation) == backward;
    std::vector<Way> ways;

    for (size_t k = 0; k < uses.size(); ++k)
        ways.push_back(way_along(uses[k], reversed));

    if (reversed)
        std::reverse(ways.begin(), ways.end());

    return ways;
}

/// A convex block with flat faces and round bores.
struct Block {
    const BRep& s; // The solid.
    double d; // The distance it is grown by.
    double tolerance; // Modelling tolerance.
    std::vector<int> faces = {}; // The outer faces.
    std::set<int> floors = {}; // The floors of blind bores.
    std::vector<Bore> bores = {}; // The bores.
    std::map<int, Sample> planes = {}; // A point and the normal of every flat face.
    std::set<int> rims = {}; // Edges round the bores' ends.
    std::set<int> seams = {}; // Edges along the bores.
    std::map<int, Sides> sides = {}; // Outer edges and the faces beside them.
    std::map<int, std::vector<Way>> outlines = {}; // Outline of every outer face.
    std::map<int, std::vector<int>> corners = {}; // Vertices and the outer faces about them.

    /// Start of an outline's edge.
    Point start_of(const Way& w) const {
        return s.m_vertices[start_vertex(s, w)].point;
    }

    /// End of an outline's edge.
    Point end_of(const Way& w) const {
        return s.m_vertices[start_vertex(s, {w.edge, !w.ahead})].point;
    }

    /// Whether a face is bounded by one circle alone.
    bool is_disc(int f) const {

        const std::vector<BRepRef>& wires = s.m_faces[f].wires;

        if (wires.size() != 1 || s.m_wires[wires[0].index].edges.size() != 1)
            return false;

        const int e = s.m_wires[wires[0].index].edges[0].index;

        return !s.m_edges[e].degenerated &&
            recognized_edge_curve(s, e).kind() == Curve::Kind::Circle;
    }

    /// Sort the faces into outer ones, floors and bores.
    void sort_faces() {

        for (int f = 0; f < s.face_count(); ++f) {
            const Surface sf = recognized_face_surface(s, f);

            if (sf.kind() == Surface::Kind::Cylinder) {
                bores.push_back({f, sf});
                continue;
            }

            require(sf.kind() == Surface::Kind::Plane, "Face is neither plane nor cylinder");
            planes[f] = need_sample(s, f, "Plane face has no sample");

            if (is_disc(f))
                floors.insert(f);
            else
                faces.push_back(f);
        }

        require(faces.size() >= 4, "Too few planar faces");
    }

    /// The two rims of a bore; throws where its wall has other edges beside its seam.
    std::vector<int> read_rims(const Bore& bore) {

        std::vector<int> round;
        std::vector<int> straight;

        for (const BRepRef& u : face_uses(s, bore.wall)) {
            require(!s.m_edges[u.index].degenerated, "Degenerate edge on hole wall");
            const Curve::Kind kind = recognized_edge_curve(s, u.index).kind();
            require(
                kind == Curve::Kind::Circle || kind == Curve::Kind::Line,
                "Unexpected curve on hole wall"
            );

            if (kind == Curve::Kind::Line)
                straight.push_back(u.index);
            else if (std::find(round.begin(), round.end(), u.index) == round.end())
                round.push_back(u.index);
        }

        const bool plain = round.size() == 2 && straight.size() == 2 && straight[0] == straight[1];
        require(plain, "Hole wall must have 2 circle rims and 1 seam");
        seams.insert(straight[0]);

        return round;
    }

    /// The end of a bore at one of its rims.
    BoreEnd read_end(const Bore& bore, int rim) {

        rims.insert(rim);
        const Vector z = bore.cyl.z().normalized();
        require(s.m_edges[rim].start_vertex == s.m_edges[rim].end_vertex, "Open hole rim");
        const std::vector<BRepRef> beside = s.edge_faces(rim);
        require(beside.size() == 2, "Non-manifold hole rim");
        const int cap = face_beside(beside, bore.wall);
        require(planes.count(cap) > 0, "Hole does not open in a planar cap");
        const Sample& plane = planes.at(cap);
        require(along_one_line(plane.out, z), "Hole cap not square to axis");
        const double height = (plane.at - bore.cyl.origin()).dot(plane.out) / z.dot(plane.out);
        const Point centre = bore.cyl.origin() + z * height;
        const Curve c = recognized_edge_curve(s, rim);
        const bool fits = c.origin().distance(centre) <= 10.0 * tolerance &&
            std::abs(c.radius() - bore.cyl.radius()) <= 10.0 * tolerance;
        require(fits, "Hole rim misaligned with bore");
        Vector up;

        if (plane.out.dot(z) > 0.0)
            up = z;
        else
            up = z * -1.0;

        return {cap, centre, height, up, floors.count(cap) > 0};
    }

    /// Read a bore's ends and put them in order.
    void read_bore(Bore& bore) {

        const Vector z = bore.cyl.z().normalized();
        const Sample wall = need_sample(s, bore.wall, "Hole wall has no sample");
        require(
            wall.out.dot(off_axis(wall.at, bore.cyl.origin(), z)) < 0.0,
            "Cylinder is not an inward bore"
        );
        const std::vector<int> round = read_rims(bore);

        for (int k = 0; k < 2; ++k)
            bore.ends[k] = read_end(bore, round[k]);

        BoreEnd& first = bore.ends[0];
        BoreEnd& last = bore.ends[1];

        if (first.floor || (!last.floor && first.up.dot(z) < 0.0))
            std::swap(first, last);

        bore.blind = last.floor;

        if (bore.blind) {
            require(!first.floor && first.up.dot(last.up) > 0.0, "Invalid blind bore");
            require(
                (first.centre - last.centre).dot(first.up) > 10.0 * tolerance,
                "Zero-depth blind bore"
            );

            return;
        }

        require(
            std::abs(bore.cyl.radius() - d) > 10.0 * tolerance,
            "Hole closes right at distance"
        );
        const bool through = first.up.dot(z) > 0.0 && last.up.dot(z) < 0.0 &&
            first.height - last.height > 10.0 * tolerance;
        require(through, "Hole does not run between opposite caps");
    }

    /// Read all bores and match them with the floors.
    void read_bores() {

        size_t blind = 0;

        for (Bore& bore : bores) {
            read_bore(bore);
            blind += bore.blind;
        }

        require(floors.size() == blind, "Unmatched blind floor");
    }

    /// Take in an edge of a face's outline.
    void add_way(int f, const Way& w) {

        const int e = w.edge;
        require(
            !rims.count(e) && !seams.count(e) && !s.m_edges[e].degenerated,
            "Unexpected edge in outer wire"
        );
        require(
            recognized_edge_curve(s, e).kind() == Curve::Kind::Line,
            "Outer face edge is not a line"
        );
        outlines[f].push_back(w);
        Sides& beside = sides[e];

        if (w.ahead) {
            require(beside.ahead < 0, "Edge traversed forward twice");
            beside.ahead = f;
        } else {
            require(beside.back < 0, "Edge traversed reversed twice");
            beside.back = f;
        }

        corners[start_vertex(s, w)].push_back(f);
    }

    /// Read the outline of every outer face.
    void read_outlines() {

        for (int f : faces) {
            int outer = 0;

            for (const BRepRef& w : s.m_faces[f].wires) {
                const std::vector<BRepRef>& uses = s.m_wires[w.index].edges;

                if (uses.size() == 1 && rims.count(uses[0].index))
                    continue;

                ++outer;
                require(outer == 1 && uses.size() >= 3, "Planar face has non- rim inner loop");

                for (const Way& way : outline_ways(s, f, w))
                    add_way(f, way);
            }

            require(outer == 1, "Planar face has no outer polygon");
        }

        require(
            static_cast<int>(sides.size() + rims.size() + seams.size()) == s.edge_count(),
            "Unaccounted edges in solid"
        );
    }

    /// Require every corner to lie behind every face and every edge to stand out.
    void check_convex() const {

        for (const std::pair<const int, std::vector<int>>& corner : corners) {
            require(corner.second.size() >= 3, "Vertex with fewer than 3 block faces");
            const Point p = s.m_vertices[corner.first].point;

            for (const std::pair<const int, Sample>& plane : planes)
                if (!floors.count(plane.first))
                    require(
                        (p - plane.second.at).dot(plane.second.out) <= 10.0 * tolerance,
                        "Block is not convex"
                    );
        }

        for (const std::pair<const int, Sides>& side : sides) {
            const Sides& f = side.second;
            require(f.ahead >= 0 && f.back >= 0 && f.ahead != f.back, "Non-manifold block edge");
            const Vector dir = (end_of({side.first, true}) - start_of({side.first, true}))
                .normalized();
            require(
                planes.at(f.ahead).out.cross(planes.at(f.back).out).dot(dir) > 1e-6,
                "Non-convex block edge"
            );
        }
    }

    /// Require a bore to stay clear of its caps' outlines.
    void check_rims(const Bore& bore) const {
        for (const BoreEnd& end : bore.ends) {
            if (end.floor || !outlines.count(end.cap))
                continue;

            for (const Way& w : outlines.at(end.cap)) {
                const Point a = start_of(w);
                const Vector along = (end_of(w) - a).normalized();
                const double off = (end.centre - a).dot(end.up.cross(along));
                require(
                    off > bore.cyl.radius() + 10.0 * tolerance,
                    "Hole too close to cap outline"
                );
            }
        }
    }

    /// Require all bores to be parallel and clear of one another.
    void check_bores() const {
        for (size_t i = 0; i < bores.size(); ++i) {
            const Bore& bore = bores[i];
            check_rims(bore);
            const Vector z = bore.cyl.z().normalized();

            for (size_t j = i + 1; j < bores.size(); ++j) {
                require(
                    along_one_line(z, bores[j].cyl.z().normalized()),
                    "Non-parallel holes fall back to general offset"
                );
                const double gap = off_axis(bores[j].ends[0].centre, bore.ends[0].centre, z)
                    .magnitude();
                require(
                    gap > bore.cyl.radius() + bores[j].cyl.radius() + 10.0 * tolerance,
                    "Parallel holes overlap"
                );
            }
        }
    }

    /// Read the block; throws where it is of another kind.
    void read() {

        sort_faces();
        read_bores();
        read_outlines();
        check_convex();
        check_bores();
    }
};

/// A quarter circle or more that rounds a corner's end of an edge.
struct CornerArc {
    int edge; // The edge.
    BRepOrientation way; // How the corner's face uses it.
    Corner from; // Where that use starts.
    Corner to; // Where it ends.
};

/// The rim of a bore's end on the grown cap.
struct GrownRim {
    int vertex = -1; // Its vertex.
    int edge = -1; // Its edge.
};

/// A block grown by a distance: its faces moved out, its edges and corners rounded.
struct GrownBlock {
    const Block& block; // The block.
    Maker maker; // The solid under construction.
    std::map<std::pair<int, int>, Corner> moved = {}; // Corners by vertex and face.
    std::map<std::pair<int, int>, int> lines = {}; // Moved edges by edge and face.
    std::map<int, std::vector<std::vector<brep_make::Use>>> loops =
        {}; // Loops of every moved face.
    std::map<int, std::vector<CornerArc>> arcs = {}; // Arcs about every vertex.

    /// Add the corners and the edges of the moved faces.
    void move_faces() {

        const BRep& s = block.s;

        for (const std::pair<const int, std::vector<int>>& corner : block.corners)
            for (int f : corner.second)
                moved[{corner.first, f}] = maker.corner(
                    s.m_vertices[corner.first].point + block.planes.at(f).out * block.d
                );

        for (const std::pair<const int, Sides>& side : block.sides) {
            const int e = side.first;
            const int va = s.m_edges[e].start_vertex;
            const int vb = s.m_edges[e].end_vertex;
            const int ahead = side.second.ahead;
            const int back = side.second.back;
            const Corner a0 = moved[{va, ahead}];
            const Corner a1 = moved[{vb, ahead}];
            const Corner b0 = moved[{vb, back}];
            const Corner b1 = moved[{va, back}];
            lines[{e, ahead}] = maker.line(a0, a1, a0.p.distance(a1.p));
            lines[{e, back}] = maker.line(b0, b1, b0.p.distance(b1.p));
        }

        for (int f : block.faces) {
            std::vector<brep_make::Use> outer;

            for (const Way& w : block.outlines.at(f))
                outer.push_back(free_use(lines[{w.edge, f}], forward));

            loops[f].push_back(outer);
        }
    }

    /// Round an edge with a cylinder.
    void round_edge(int e, const Sides& f) {

        const BRep& s = block.s;
        const int va = s.m_edges[e].start_vertex;
        const int vb = s.m_edges[e].end_vertex;
        const Point pa = s.m_vertices[va].point;
        const Point pb = s.m_vertices[vb].point;
        const double len = pa.distance(pb);
        const double d = block.d;
        const Vector dir = (pb - pa) * (1.0 / len);
        const Vector na = block.planes.at(f.ahead).out;
        const Vector nb = block.planes.at(f.back).out;
        const double turn = std::atan2(na.cross(nb).dot(dir), na.dot(nb));
        require(turn > 1e-6 && turn < pi, "Invalid convex edge turn");
        const Corner aa = moved[{va, f.ahead}];
        const Corner ab = moved[{va, f.back}];
        const Corner ba = moved[{vb, f.ahead}];
        const Corner bb = moved[{vb, f.back}];
        const Vector y = dir.cross(na);
        const int arc_a = maker.circle(
            pa,
            na,
            y,
            d,
            {0.0, turn},
            aa.vertex,
            ab.vertex
        );
        const int arc_b = maker.circle(
            pb,
            na,
            y,
            d,
            {0.0, turn},
            ba.vertex,
            bb.vertex
        );
        const Point p00 = uv_point(0.0, 0.0);
        const Point p10 = uv_point(turn, 0.0);
        const Point p11 = uv_point(turn, len);
        const Point p01 = uv_point(0.0, len);
        const std::array<Way, 4> ways{
            Way{arc_a, true},
            Way{lines[{e, f.back}], false},
            Way{arc_b, false},
            Way{lines[{e, f.ahead}], false}
        };
        maker.quad(
            Surface::cylinder(
                pa,
                dir,
                na,
                d,
                {0.0, turn, 0.0, len}
            ),
            ways,
            {p00, p10, p11, p01}
        );
        arcs[va].push_back({arc_a, backward, ab, aa});
        arcs[vb].push_back({arc_b, forward, ba, bb});
    }

    /// The arcs about a vertex, each starting where the one before it ends.
    std::vector<CornerArc> ordered_arcs(int vertex) {

        std::vector<CornerArc> rest = arcs[vertex];
        require(rest.size() >= 3, "Too few corner arcs");
        std::vector<CornerArc> ordered = {rest[0]};
        rest.erase(rest.begin());

        while (!rest.empty()) {
            size_t k = 0;

            while (k < rest.size() && rest[k].from.vertex != ordered.back().to.vertex)
                ++k;

            require(k < rest.size(), "Corner arcs do not chain");
            ordered.push_back(rest[k]);
            rest.erase(rest.begin() + k);
        }

        require(
            ordered.back().to.vertex == ordered.front().from.vertex,
            "Corner arc loop not closed"
        );

        return ordered;
    }

    /// Round a corner with a sphere.
    void round_corner(int vertex, const std::vector<int>& faces) {

        const std::vector<CornerArc> ordered = ordered_arcs(vertex);
        Vector sum(0, 0, 0);

        for (int f : faces)
            sum += block.planes.at(f).out;

        require(sum.magnitude() > 1e-6, "Degenerate corner normal cone");
        const int sphere = maker.corner_sphere(
            block.s.m_vertices[vertex].point,
            sum.normalized(),
            block.d
        );
        std::vector<brep_make::Use> uses;

        for (const CornerArc& arc : ordered)
            uses.push_back({
                arc.edge,
                arc.way,
                maker.uv_on(sphere, arc.from.p),
                maker.uv_on(sphere, arc.to.p),
                false
            });

        maker.face_on(sphere, uses);
    }

    /// Add the rim of a bore on its grown cap.
    GrownRim cap_rim(const BoreEnd& end, const Vector& x, double r) {

        const Point centre = end.centre + end.up * block.d;
        GrownRim rim;
        rim.vertex = maker.out.add_vertex(centre + x * r);
        rim.edge = maker.circle(
            centre,
            x,
            end.up.cross(x),
            r,
            {0.0, tau},
            rim.vertex,
            rim.vertex
        );
        loops[end.cap].push_back({free_use(rim.edge, backward)});

        return rim;
    }

    /// Round a bore's end with a part of a torus down to a circle or a point.
    void round_rim(
        const BoreEnd& end,
        const Vector& x,
        double r,
        const GrownRim& rim,
        const GrownRim& low,
        double reach
    ) {

        const double d = block.d;
        const int meridian = maker.circle(
            end.centre + x * r,
            x,
            end.up,
            d,
            {quarter, reach},
            rim.vertex,
            low.vertex
        );
        const Point p00 = uv_point(0.0, quarter);
        const Point p10 = uv_point(tau, quarter);
        const Point p11 = uv_point(tau, reach);
        const Point p01 = uv_point(0.0, reach);
        const std::array<Way, 4> ways{
            Way{rim.edge, true},
            Way{meridian, true},
            Way{low.edge, false},
            Way{meridian, false}
        };
        maker.quad(
            Surface::torus(
                end.centre,
                end.up,
                x,
                r,
                d,
                {0.0, tau, quarter, reach}
            ),
            ways,
            {p00, p10, p11, p01}
        );
    }

    /// Round a bore's end down to a circle of its own.
    GrownRim round_to_circle(
        const BoreEnd& end,
        const Vector& x,
        double r,
        const GrownRim& rim,
        const Point& centre,
        double low_r,
        double reach
    ) {

        GrownRim low;
        low.vertex = maker.out.add_vertex(centre + x * low_r);
        low.edge = maker.circle(
            centre,
            x,
            end.up.cross(x),
            low_r,
            {0.0, tau},
            low.vertex,
            low.vertex
        );
        round_rim(
            end,
            x,
            r,
            rim,
            low,
            reach
        );

        return low;
    }

    /// Round a bore's end down to the point of the axis where the rounding closes it.
    void round_to_point(
        const BoreEnd& end,
        const Vector& x,
        double r,
        const GrownRim& rim
    ) {

        const double reach = std::acos(-r / block.d);
        GrownRim low;
        low.vertex = maker.out.add_vertex(end.centre + end.up * (block.d * std::sin(reach)));
        low.edge = maker.pole(low.vertex);
        round_rim(
            end,
            x,
            r,
            rim,
            low,
            reach
        );
    }

    /// Grow into a blind bore: a dimple, or a rounding down to what is left of its floor.
    void grow_blind(const Bore& bore) {

        const double d = block.d;
        const double r = bore.cyl.radius();
        const double slack = 10.0 * block.tolerance;
        const Vector x = bore.cyl.x().normalized();
        const BoreEnd& end = bore.ends[0];
        const GrownRim rim = cap_rim(end, x, r);
        require(!(r > d + slack), "Narrowed blind bore falls back to general offset");
        const double floor = d - (end.centre - bore.ends[1].centre).dot(end.up);
        double dimple;

        if (d > r)
            dimple = std::sqrt(d * d - r * r);
        else
            dimple = 0.0;

        if (d > r + slack && floor < dimple - slack) {
            round_to_point(
                end,
                x,
                r,
                rim
            );

            return;
        }

        require(
            d > r + slack && floor > dimple + slack,
            "Borderline blind bore falls back to general offset"
        );
        const double reach = pi - std::asin(std::clamp(floor / d, 0.0, 1.0));
        const double low_r = r + d * std::cos(reach);
        require(low_r > slack, "Blind floor radius near zero");
        const Point centre = end.centre + end.up * floor;
        const GrownRim low = round_to_circle(
            end,
            x,
            r,
            rim,
            centre,
            low_r,
            reach
        );
        maker.face(Surface::plane(centre, end.up, x), {{free_use(low.edge, forward)}});
    }

    /// Grow into a bore that runs through, narrowing it or closing both its ends.
    void grow_through(const Bore& bore) {

        const double d = block.d;
        const double r = bore.cyl.radius();
        const Vector x = bore.cyl.x().normalized();
        const bool narrowed = r > d;
        std::array<GrownRim, 2> low;

        for (int k = 0; k < 2; ++k) {
            const GrownRim rim = cap_rim(bore.ends[k], x, r);

            if (narrowed)
                low[k] = round_to_circle(
                    bore.ends[k],
                    x,
                    r,
                    rim,
                    bore.ends[k].centre,
                    r - d,
                    pi
                );
            else
                round_to_point(
                    bore.ends[k],
                    x,
                    r,
                    rim
                );
        }

        if (narrowed)
            narrow_wall(bore, low);
    }

    /// Add the wall that is left of a bore between its two narrowed rims.
    void narrow_wall(const Bore& bore, const std::array<GrownRim, 2>& low) {

        const double r = bore.cyl.radius() - block.d;
        const Vector x = bore.cyl.x().normalized();
        const Point bot = bore.ends[1].centre;
        const double height = bore.ends[0].height - bore.ends[1].height;
        const Corner foot{low[1].vertex, bot + x * r};
        const Corner head{low[0].vertex, bore.ends[0].centre + x * r};
        const int seam = maker.line(foot, head, height);
        const Point p00 = uv_point(0.0, 0.0);
        const Point p10 = uv_point(tau, 0.0);
        const Point p11 = uv_point(tau, height);
        const Point p01 = uv_point(0.0, height);
        const std::array<Way, 4>
            ways{Way{low[0].edge, true}, Way{seam, false}, Way{low[1].edge, true}, Way{seam, true}};
        maker.quad(
            Surface::cylinder(
                bot,
                bore.cyl.z().normalized(),
                x,
                r,
                {0.0, tau, 0.0, height}
            ),
            ways,
            {p01, p11, p10, p00}
        );
    }

    /// The grown solid.
    BRep build() {

        move_faces();

        for (const std::pair<const int, Sides>& side : block.sides)
            round_edge(side.first, side.second);

        for (const std::pair<const int, std::vector<int>>& corner : block.corners)
            round_corner(corner.first, corner.second);

        for (const Bore& bore : block.bores)
            if (bore.blind)
                grow_blind(bore);
            else
                grow_through(bore);

        for (int f : block.faces) {
            const Sample& plane = block.planes.at(f);
            maker.face(
                Surface::plane(plane.at + plane.out * block.d, plane.out, square_to(plane.out)),
                loops[f]
            );
        }

        brep_make::solid(maker.out, maker.faces, "Grown convex or drilled polyhedron");

        return maker.out;
    }
};

/// A convex block with flat faces, bored or not, grown by a distance.
BRep grown_polytope_or_drilled(const BRep& s, double d, double tolerance) {

    require(
        d > 10.0 * tolerance && s.solid_count() == 1 && s.m_solids[0].shells.size() == 1,
        "Not single-shell solid"
    );
    Block block{s, d, tolerance};
    block.read();
    GrownBlock grown{block, {tolerance}};

    return grown.build();
}

// ═══════════════════════════════════════════════════════════════════════════
// Prisms on polygons
// ═══════════════════════════════════════════════════════════════════════════
/// A prism's two flat caps and the way from one to the other.
struct PrismCaps {
    int top = -1; // The upper cap.
    int bot = -1; // The lower cap.
    Vector up; // The unit way up.
};

/// Whether every face but two is square to a direction.
bool walls_square(const std::vector<Sample>& samples, int f, int g) {

    for (int w = 0; w < static_cast<int>(samples.size()); ++w)
        if (w != f && w != g && std::abs(samples[w].out.dot(samples[f].out)) > 1e-6)
            return false;

    return true;
}

/// The caps in order, the upper one first.
PrismCaps ordered_caps(const std::vector<Sample>& samples, int f, int g) {

    if ((samples[f].at - samples[g].at).dot(samples[f].out) > 0.0)
        return {f, g, samples[f].out.normalized()};

    return {g, f, samples[g].out.normalized()};
}

/// The two opposite caps of a solid whose other faces are all square to them.
PrismCaps find_caps(const std::vector<Sample>& samples) {

    const int count = static_cast<int>(samples.size());

    for (int f = 0; f < count; ++f)
        for (int g = f + 1; g < count; ++g)
            if (samples[f].out.dot(samples[g].out) <= -1.0 + 1e-6 && walls_square(samples, f, g))
                return ordered_caps(samples, f, g);

    throw std::runtime_error("No opposite prism caps");
}

/// Require every edge to be a line, in a cap or along the prism.
void check_prism_edges(const BRep& s, const PrismCaps& caps) {

    const std::map<int, int> top = use_counts(s, caps.top);
    const std::map<int, int> bot = use_counts(s, caps.bot);

    for (int e = 0; e < s.edge_count(); ++e) {
        require(!s.m_edges[e].degenerated, "Degenerate prism edge");
        const Curve c = recognized_edge_curve(s, e);
        require(c.kind() == Curve::Kind::Line, "Non-linear prism edge");

        if (top.count(e) || bot.count(e))
            continue;

        const std::pair<double, double> t = c.domain();
        require(
            along_one_line((c.point_at(t.second) - c.point_at(t.first)).normalized(), caps.up),
            "Tilted vertical edge"
        );
    }
}

/// Require the walls to keep their neighbours when all faces move out.
void check_prism_move(const BRep& s, double d, double tolerance) {

    std::map<int, double> dists;

    for (int f = 0; f < s.face_count(); ++f)
        dists[f] = d;

    const BRep moved = brep_tweak::move(s, dists, tolerance);
    require(
        moved.face_count() == s.face_count() && moved.edge_count() == s.edge_count(),
        "Prism topology changed under move"
    );
}

/// A corner of a grown prism at one of its caps.
struct CapCorner {
    Point p; // The prism's corner.
    int cap = -1; // Vertex on the moved cap.
    Corner in; // Corner of the moved wall before it.
    Corner out; // Corner of the moved wall behind it.
    int rise_in = -1; // Edge from the cap to the wall before.
    int rise_out = -1; // Edge from the cap to the wall behind.
};

/// An upright edge of a prism and what it grows to.
struct PrismCorner {
    CapCorner top; // Its upper end.
    CapCorner bot; // Its lower end.
    Vector along; // Direction of the wall behind it.
    Vector out; // Normal of the wall behind it.
    double length = 0.0; // Length of that wall.
    double turn = 0.0; // Angle from the normal of the wall before it.
    int side_in = -1; // Moved upright edge of the wall before.
    int side_out = -1; // Moved upright edge of the wall behind.
};

/// The heights a moved wall takes up along its own way.
struct WallSpan {
    double length; // Length of the prism's own wall.
    double start; // Where the moved wall starts.
    double end; // Where the moved wall ends.
    std::array<double, 4> domain; // Domain of the cylinders beside it.
};

/// A prism on polygons grown by a distance: its faces moved out, its convex edges rounded.
struct GrownPrism {
    const BRep& s; // The prism.
    double d; // The distance.
    PrismCaps caps; // Its caps.
    double height; // Its height.
    Maker maker; // The solid under construction.
    std::vector<std::vector<brep_make::Use>> top_loops = {}; // Loops of the moved upper cap.
    std::vector<std::vector<brep_make::Use>> bot_loops = {}; // Loops of the moved lower cap.

    /// The upright edges round a loop of the upper cap.
    std::vector<PrismCorner> read_loop(const BRepRef& wire) const {

        const Vector& up = caps.up;
        std::vector<PrismCorner> loop;

        for (const Way& w : outline_ways(s, caps.top, wire)) {
            PrismCorner corner;
            corner.top.p = s.m_vertices[start_vertex(s, w)].point;
            corner.bot.p = corner.top.p - up * height;
            loop.push_back(corner);
        }

        const size_t m = loop.size();
        require(m >= 3, "Prism loop has fewer than 3 edges");

        for (size_t k = 0; k < m; ++k) {
            const Vector way = loop[(k + 1) % m].top.p - loop[k].top.p;
            loop[k].length = way.magnitude();
            require(loop[k].length > 10.0 * maker.tolerance, "Zero-length prism top edge");
            loop[k].along = way * (1.0 / loop[k].length);
            loop[k].out = loop[k].along.cross(up).normalized();
        }

        return loop;
    }

    /// Round an upright edge with a cylinder and return its arcs, the upper one first.
    std::array<int, 2> round_side(PrismCorner& c, const Vector& before) {

        c.side_in = maker.line(c.bot.in, c.top.in, height);
        c.side_out = maker.line(c.bot.out, c.top.out, height);
        const Vector y = caps.up.cross(before);
        const int top = maker.circle(
            c.top.p,
            before,
            y,
            d,
            {0.0, c.turn},
            c.top.in.vertex,
            c.top.out.vertex
        );
        const int bot = maker.circle(
            c.bot.p,
            before,
            y,
            d,
            {0.0, c.turn},
            c.bot.in.vertex,
            c.bot.out.vertex
        );
        const Point p00 = uv_point(0.0, 0.0);
        const Point p10 = uv_point(c.turn, 0.0);
        const Point p11 = uv_point(c.turn, height);
        const Point p01 = uv_point(0.0, height);
        const std::array<Way, 4>
            ways{Way{bot, true}, Way{c.side_out, true}, Way{top, false}, Way{c.side_in, false}};
        maker.quad(
            Surface::cylinder(
                c.bot.p,
                caps.up,
                before,
                d,
                {0.0, c.turn, 0.0, height}
            ),
            ways,
            {p00, p10, p11, p01}
        );

        return {top, bot};
    }

    /// Add the quarter circles from a cap's corner to the two walls beside it.
    void rise(
        CapCorner& c,
        const Vector& up,
        const Vector& before,
        const Vector& behind
    ) {

        c.rise_in = maker.circle(
            c.p,
            up,
            before,
            d,
            {0.0, quarter},
            c.cap,
            c.in.vertex
        );
        c.rise_out = maker.circle(
            c.p,
            up,
            behind,
            d,
            {0.0, quarter},
            c.cap,
            c.out.vertex
        );
    }

    /// Round a corner with a sphere, its three arcs seen from outside.
    void round_corner(
        const CapCorner& c,
        const Vector& up,
        const Vector& before,
        const Vector& behind,
        int arc,
        bool top
    ) {

        const int sphere = maker.corner_sphere(c.p, (up + before + behind).normalized(), d);
        const Point cap = maker.uv_on(sphere, c.p + up * d);
        const Point in = maker.uv_on(sphere, c.in.p);
        const Point out = maker.uv_on(sphere, c.out.p);

        if (top)
            maker.face_on(
                sphere,
                {
                    {c.rise_in, forward, cap, in},
                    {arc, forward, in, out},
                    {c.rise_out, backward, out, cap}
                }
            );
        else
            maker.face_on(
                sphere,
                {
                    {c.rise_out, forward, cap, out},
                    {arc, backward, out, in},
                    {c.rise_in, backward, in, cap}
                }
            );
    }

    /// Grow an upright edge that stands out.
    void grow_convex(PrismCorner& c, const Vector& before) {

        c.top.in.p = c.top.p + before * d;
        c.top.out.p = c.top.p + c.out * d;
        c.bot.in.p = c.bot.p + before * d;
        c.bot.out.p = c.bot.p + c.out * d;

        for (Corner* corner : {&c.top.in, &c.top.out, &c.bot.in, &c.bot.out})
            corner->vertex = maker.out.add_vertex(corner->p);

        const std::array<int, 2> arcs = round_side(c, before);
        const Vector down = caps.up * -1.0;
        rise(
            c.top,
            caps.up,
            before,
            c.out
        );
        rise(
            c.bot,
            down,
            before,
            c.out
        );
        round_corner(
            c.top,
            caps.up,
            before,
            c.out,
            arcs[0],
            true
        );
        round_corner(
            c.bot,
            down,
            before,
            c.out,
            arcs[1],
            false
        );
    }

    /// Add the quarter ellipse from a cap's corner to where the two walls beside it cross.
    void dip(
        CapCorner& c,
        const Vector& x,
        const Vector& y,
        double major
    ) {

        const Curve ellipse = Curve::ellipse(
            c.p,
            x,
            y,
            major,
            d,
            -quarter,
            0.0
        );
        c.rise_in = maker.edge(
            ellipse,
            -quarter,
            0.0,
            c.cap,
            c.in.vertex
        );
        c.rise_out = c.rise_in;
    }

    /// Grow an upright edge that goes in: its walls cross further out.
    void grow_reflex(PrismCorner& c, const Vector& before) {

        const double denom = 1.0 + before.dot(c.out);
        require(denom > 1e-6, "Hairpin reflex corner");
        const Vector delta = (before + c.out) * (d / denom);
        c.top.in = maker.corner(c.top.p + delta);
        c.top.out = c.top.in;
        c.bot.in = maker.corner(c.bot.p + delta);
        c.bot.out = c.bot.in;
        c.side_in = maker.line(c.bot.in, c.top.in, height);
        c.side_out = c.side_in;
        const double major = delta.magnitude();
        const Vector x = delta * (1.0 / major);
        dip(
            c.top,
            x,
            caps.up * -1.0,
            major
        );
        dip(
            c.bot,
            x,
            caps.up,
            major
        );
    }

    /// Grow every upright edge of a loop.
    void grow_corners(std::vector<PrismCorner>& loop) {

        const size_t m = loop.size();
        const Vector& up = caps.up;

        for (size_t k = 0; k < m; ++k) {
            PrismCorner& c = loop[k];
            const Vector before = loop[(k + m - 1) % m].out;
            c.turn = std::atan2(before.cross(c.out).dot(up), before.dot(c.out));
            const double turn = std::abs(c.turn);
            require(turn > 1e-5 && std::abs(turn - pi) > 1e-5, "Collinear or cusp prism corner");
            c.top.cap = maker.out.add_vertex(c.top.p + up * d);
            c.bot.cap = maker.out.add_vertex(c.bot.p - up * d);

            if (c.turn > 0.0)
                grow_convex(c, before);
            else
                grow_reflex(c, before);
        }
    }

    /// Move the wall between two upright edges out and return its edges, the upper one first.
    std::array<int, 2> move_wall(const PrismCorner& c, const PrismCorner& next) {

        const double length = c.top.out.p.distance(next.top.in.p);
        const bool kept = length > 10.0 * maker.tolerance &&
            (next.top.in.p - c.top.out.p).dot(c.along) > 0.0;
        require(kept, "Shifted wall reversed");
        const int top = maker.line(c.top.out, next.top.in, length);
        const int bot = maker.line(c.bot.out, next.bot.in, length);
        std::vector<brep_make::Use> loop;
        loop.push_back(free_use(bot, forward));
        loop.push_back(free_use(next.side_in, forward));
        loop.push_back(free_use(top, backward));
        loop.push_back(free_use(c.side_out, backward));
        maker.face(Surface::plane(c.bot.out.p, c.out, c.along), {loop});

        return {top, bot};
    }

    /// The heights a wall takes up along its own way.
    WallSpan span_of(const PrismCorner& c, const PrismCorner& next) const {

        const double start = (c.top.out.p - c.top.p).dot(c.along);
        const double end = c.length + (next.top.in.p - next.top.p).dot(c.along);

        return {
            c.length,
            start,
            end,
            {0.0, quarter, std::min(0.0, start), std::max(c.length, end)}
        };
    }

    /// Round the edge between a wall and the upper cap with a cylinder.
    void round_top(
        const PrismCorner& c,
        const PrismCorner& next,
        int cap,
        int wall
    ) {

        const WallSpan span = span_of(c, next);
        const Point near = uv_point(0.0, 0.0);
        const Point far = uv_point(0.0, span.length);
        const Point low = uv_point(quarter, span.start);
        const Point high = uv_point(quarter, span.end);
        std::vector<brep_make::Use> loop;
        loop.push_back({c.top.rise_out, forward, near, low, c.turn > 0.0});
        loop.push_back(straight_use(
            wall,
            forward,
            low,
            high
        ));
        loop.push_back({next.top.rise_in, backward, high, far, next.turn > 0.0});
        loop.push_back(straight_use(
            cap,
            backward,
            far,
            near
        ));
        maker.face(
            Surface::cylinder(
                c.top.p,
                c.along,
                caps.up,
                d,
                span.domain
            ),
            {loop}
        );
    }

    /// Round the edge between a wall and the lower cap with a cylinder.
    void round_bottom(
        const PrismCorner& c,
        const PrismCorner& next,
        int cap,
        int wall
    ) {

        const WallSpan span = span_of(c, next);
        const Point near = uv_point(quarter, 0.0);
        const Point far = uv_point(quarter, span.length);
        const Point low = uv_point(0.0, span.start);
        const Point high = uv_point(0.0, span.end);
        std::vector<brep_make::Use> loop;
        loop.push_back({c.bot.rise_out, backward, low, near, c.turn > 0.0});
        loop.push_back(straight_use(
            cap,
            forward,
            near,
            far
        ));
        loop.push_back({next.bot.rise_in, forward, far, high, next.turn > 0.0});
        loop.push_back(straight_use(
            wall,
            backward,
            high,
            low
        ));
        maker.face(
            Surface::cylinder(
                c.bot.p,
                c.along,
                c.out,
                d,
                span.domain
            ),
            {loop}
        );
    }

    /// Grow the walls of a loop and add its loops on both caps.
    void grow_loop(const BRepRef& wire) {

        const Vector& up = caps.up;
        std::vector<PrismCorner> loop = read_loop(wire);
        grow_corners(loop);
        const size_t m = loop.size();
        std::vector<brep_make::Use> top;
        std::vector<brep_make::Use> bot(m);

        for (size_t k = 0; k < m; ++k) {
            const PrismCorner& c = loop[k];
            const PrismCorner& next = loop[(k + 1) % m];
            const Corner t0{c.top.cap, c.top.p + up * d};
            const Corner t1{next.top.cap, next.top.p + up * d};
            const Corner b0{c.bot.cap, c.bot.p - up * d};
            const Corner b1{next.bot.cap, next.bot.p - up * d};
            const int above = maker.line(t0, t1, c.length);
            const int below = maker.line(b0, b1, c.length);
            top.push_back(free_use(above, forward));
            bot[m - 1 - k] = free_use(below, backward);
            const std::array<int, 2> wall = move_wall(c, next);
            round_top(
                c,
                next,
                above,
                wall[0]
            );
            round_bottom(
                c,
                next,
                below,
                wall[1]
            );
        }

        top_loops.push_back(top);
        bot_loops.push_back(bot);
    }

    /// The grown solid, its caps on given points of the prism's.
    BRep build(const Point& top, const Point& bot) {

        const Vector& up = caps.up;

        for (const BRepRef& w : s.m_faces[caps.top].wires)
            grow_loop(w);

        const Vector x = square_to(up);
        maker.face(Surface::plane(top + up * d, remeasured(up), x), top_loops);
        maker.face(Surface::plane(bot - up * d, up * -1.0, x), bot_loops);
        brep_make::solid(maker.out, maker.faces, "Grown polygonal prism");

        return maker.out;
    }
};

/// A prism on polygons grown by a distance.
BRep grown_polygonal_prism(const BRep& s, double d, double tolerance) {

    const bool single = s.solid_count() == 1 && s.m_solids[0].shells.size() == 1;
    require(d > 10.0 * tolerance && single && s.face_count() >= 5, "Not a polygonal prism");
    std::vector<Sample> samples;

    for (int f = 0; f < s.face_count(); ++f) {
        require(
            recognized_face_surface(s, f).kind() == Surface::Kind::Plane,
            "Non-planar prism face"
        );
        samples.push_back(need_sample(s, f, "Missing prism face sample"));
    }

    const PrismCaps caps = find_caps(samples);
    const Point top = samples[caps.top].at;
    const Point bot = samples[caps.bot].at;
    const double height = (top - bot).dot(caps.up);
    require(height > 10.0 * tolerance, "Zero prism height");
    check_prism_edges(s, caps);
    check_prism_move(s, d, tolerance);
    GrownPrism grown{s, d, caps, height, {tolerance}};

    return grown.build(top, bot);
}

// ═══════════════════════════════════════════════════════════════════════════
// Faces moved out and edges rounded
// ═══════════════════════════════════════════════════════════════════════════
/// The result of a way to grow a solid, or none where the solid is of another kind.
std::optional<BRep> attempt(
    BRep (*way)(const BRep&, double, double),
    const BRep& s,
    double by,
    double tolerance
) {
    try {
        return way(s, by, tolerance);
    } catch (const std::exception&) {
        return {};
    }
}

/// The offset of a solid built directly, where it is of a kind that can be.
std::optional<BRep> direct_offset(const BRep& s, double by, double tolerance) {

    std::vector<BRep (*)(const BRep&, double, double)> ways;

    if (s.face_count() == 1)
        ways.push_back(closed_revolution_offset);

    if (by > 0.0) {
        ways.push_back(grown_polytope_or_drilled);
        ways.push_back(grown_polygonal_prism);
        ways.push_back(convex_turned_grown);

        if (s.face_count() == 3) {
            ways.push_back(oblique_cylinder_grown);
            ways.push_back(extruded_prism_grown);
        }
    } else if (s.face_count() == 3) {
        ways.push_back(extruded_prism_shrunk);
    }

    ways.push_back(coaxial_turned_offset);

    for (BRep (*way)(const BRep&, double, double) : ways) {
        const std::optional<BRep> grown = attempt(
            way,
            s,
            by,
            tolerance
        );

        if (grown)
            return grown;
    }

    return {};
}

/// Require that no cone's tip has to grow into a ball.
void check_tips(const BRep& s, const std::set<int>& open, double by) {
    for (int f = 0; f < s.face_count(); ++f) {
        if (open.count(f))
            continue;

        bool turns_at_tip;

        if (by > 0.0)
            turns_at_tip = cone_convex_apex(s, f);
        else
            turns_at_tip = cone_concave_apex(s, f);

        if (!turns_at_tip)
            continue;

        for (const BRepRef& u : face_uses(s, f))
            require(!s.m_edges[u.index].degenerated, "Cone apex requires Minkowski ball");
    }
}

/// The creases between moved faces that the offset rounds.
std::vector<int> edges_to_round(const BRep& s, const std::set<int>& open, double by) {

    Creases creases = creases_of(s);

    if (by > 0.0)
        std::swap(creases.convex, creases.concave);

    std::vector<int> rounded;

    for (int e : creases.concave) {
        const std::vector<BRepRef> faces = s.edge_faces(e);

        if (faces.size() != 2)
            continue;

        const bool open0 = open.count(faces[0].index) > 0;
        const bool open1 = open.count(faces[1].index) > 0;

        if (!open0 && !open1)
            rounded.push_back(e);
        else if (open0 != open1 && by < 0.0)
            throw std::runtime_error("Concave edge beside opening cannot be rounded by face move");
    }

    return rounded;
}

/// Marks that faces are being rounded, so that a fillet's own offset does not round again.
struct RoundingGuard {
    static thread_local bool active; // Whether a rounding is under way.

    RoundingGuard() {

        require(!active, "Nested moved_and_rounded fillet fallback");
        active = true;
    }

    ~RoundingGuard() {
        active = false;
    }

    RoundingGuard(const RoundingGuard&) = delete;

    RoundingGuard& operator=(const RoundingGuard&) = delete;
};

thread_local bool RoundingGuard::active = false;

/// The wedge that rounds the rim where a plane cuts a cylinder aslant, or none for another edge.
std::optional<BRep> slanted_rim_wedge(
    const BRep& s,
    int edge,
    double by,
    double tolerance
) {

    const std::vector<BRepRef> faces = s.edge_faces(edge);

    if (s.m_edges[edge].start_vertex != s.m_edges[edge].end_vertex || faces.size() != 2)
        return {};

    int flat = faces[0].index;
    int wall = faces[1].index;

    if (recognized_face_surface(s, flat).kind() == Surface::Kind::Cylinder)
        std::swap(flat, wall);

    const Surface cylinder = recognized_face_surface(s, wall);

    if (recognized_face_surface(s, flat).kind() != Surface::Kind::Plane ||
        cylinder.kind() != Surface::Kind::Cylinder)
        return {};

    const Sample plane = need_sample(s, flat, "Missing face sample");
    const Sample round = need_sample(s, wall, "Missing face sample");
    const EllipsePath path(cylinder, plane);

    if (!(std::abs(path.lean) > 1e-6 && std::abs(std::abs(path.lean) - 1.0) > 1e-6))
        return {};

    require(
        round.out.dot(off_axis(round.at, path.origin, path.axis)) > 0.0,
        "Not an outer cylinder"
    );

    return canal_wedge(
        path,
        {0.0, tau},
        by,
        {},
        tolerance
    );
}

/// Round a grown solid's edges, slanted rims with wedges along the ellipses of the solid itself.
BRep rounded_with_wedges(
    const BRep& s,
    const BRep& moved,
    const std::vector<int>& edges,
    double by,
    double tolerance
) {

    std::vector<brep_fillet::Edge> regular;
    std::vector<BRep> wedges;

    for (int e : edges) {
        const std::optional<BRep> wedge = slanted_rim_wedge(
            s,
            e,
            by,
            tolerance
        );

        if (wedge)
            wedges.push_back(*wedge);
        else
            regular.push_back({e, by});
    }

    require(!wedges.empty(), "Fillet failed with no oblique cylinder-plane edges");
    BRep res = moved;

    if (!regular.empty())
        res = brep_fillet::fillet(moved, regular, tolerance);

    for (const BRep& w : wedges)
        res = bop_op(res, w, bop::Operation::Difference);

    return res;
}

/// Move all faces but the open ones by a distance and round the edges that turn out by it.
BRep moved_and_rounded(
    const BRep& s,
    const std::set<int>& open,
    double by,
    bool round_edges,
    double tolerance
) {

    if (open.empty() && round_edges) {
        const std::optional<BRep> direct = direct_offset(s, by, tolerance);

        if (direct)
            return *direct;
    }

    check_tips(s, open, by);
    std::vector<int> edges;

    if (round_edges)
        edges = edges_to_round(s, open, by);

    std::map<int, double> dists;

    for (int f = 0; f < s.face_count(); ++f)
        if (!open.count(f))
            dists[f] = by;

    const BRep moved = brep_tweak::move(s, dists, tolerance);

    if (edges.empty())
        return moved;

    const RoundingGuard guard;
    std::vector<brep_fillet::Edge> fillets;

    for (int e : edges)
        fillets.push_back({e, std::abs(by)});

    try {
        return brep_fillet::fillet(moved, fillets, tolerance);
    } catch (const std::exception&) {
        if (!(by > 0.0 && open.empty()))
            throw;
    }

    return rounded_with_wedges(
        s,
        moved,
        edges,
        by,
        tolerance
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Cavities cut by half spaces and round solids
// ═══════════════════════════════════════════════════════════════════════════
/// Whether a face runs all the way round an axis.
bool is_full_turn_face(const BRep& b, int face, const Vector& axis) {

    for (const BRepRef& u : face_uses(b, face)) {
        if (b.m_edges[u.index].degenerated)
            continue;

        const Curve c = recognized_edge_curve(b, u.index);

        if (c.kind() == Curve::Kind::Circle && c.is_closed() && along_one_line(c.z(), axis))
            return true;
    }

    return false;
}

/// Whether a face is the wall of a round bore or of a spherical hollow.
bool is_bore_wall(const BRep& s, int f) {

    const Surface sf = recognized_face_surface(s, f);
    const std::optional<Sample> in = face_sample(s, f);

    if (!in)
        return false;

    if (sf.kind() == Surface::Kind::Cylinder && is_full_turn_face(s, f, sf.z()))
        return in->out.dot(off_axis(in->at, sf.origin(), sf.z())) < 0.0;

    if (sf.kind() == Surface::Kind::Sphere && is_full_turn_face(s, f, sf.z()))
        return in->out.dot(in->at - sf.origin()) < 0.0;

    return false;
}

/// What a face does to a cavity.
enum class Erosion {
    Cut, // It was cut or left as it is.
    Refused, // The face cannot be cut this way.
    Emptied, // Nothing is left of it.
};

/// The points at least a distance within a solid, cut out of it face by face.
struct Eroded {
    const BRep& s; // The solid.
    const std::set<int>& open; // Faces that do not move.
    double t; // The distance.
    double tolerance; // Modelling tolerance.
    double slack; // How far a point may lie beyond a face it should lie behind.
    std::vector<Point> points = {}; // The vertices and a point of every face.
    Point middle = {}; // Middle of the solid's box.
    double reach = 0.0; // A length beyond the solid.
    BRep cavity = {}; // What is left so far.
    std::vector<BRep> bores = {}; // Solids to take out at the end.

    Eroded(
        const BRep& s,
        const std::set<int>& open,
        double t,
        double tolerance
    )
        : s(s),
        open(open),
        t(t),
        tolerance(tolerance),
        slack(100.0 * tolerance) {
    }

    /// Whether bores hold all concave edges and all moved faces are planes or round.
    bool is_covered() const {

        for (int e : creases_of(s).concave) {
            const std::vector<BRepRef> faces = s.edge_faces(e);

            if (faces.size() != 2 ||
                (!is_bore_wall(s, faces[0].index) && !is_bore_wall(s, faces[1].index)))
                return false;
        }

        for (int f = 0; f < s.face_count(); ++f) {
            if (open.count(f))
                continue;

            const Surface sf = recognized_face_surface(s, f);

            if (sf.kind() != Surface::Kind::Plane && !turns(sf))
                return false;
        }

        return true;
    }

    /// Gather the points to test and start from the whole solid.
    void begin() {

        for (const BRepVertex& v : s.m_vertices)
            points.push_back(v.point);

        for (int f = 0; f < s.face_count(); ++f) {
            const std::optional<Sample> sample = face_sample(s, f);

            if (sample)
                points.push_back(sample->at);
        }

        const Box3 box = brep_box(s);
        middle = box.lo + (box.hi - box.lo) * 0.5;
        reach = box.lo.distance(box.hi) + 4.0 * t + 10.0;
        cavity = s;
    }

    /// Keep what lies within a solid.
    Erosion keep_within(const BRep& body) {

        cavity = bop_op(cavity, body, bop::Operation::Intersection);

        return Erosion::Cut;
    }

    /// Drop a round no greater than the distance; nothing is left where it is the whole solid.
    Erosion drop_round(bool whole) {

        if (!whole)
            return Erosion::Cut;

        cavity = BRep();

        return Erosion::Emptied;
    }

    /// Cut along a plane.
    Erosion cut_plane(const Sample& in) {

        for (const Point& q : points)
            if ((q - in.at).dot(in.out) > slack)
                return Erosion::Refused;

        return keep_within(halfspace_box(in.at - in.out * t, in.out * -1.0, 2.0 * reach));
    }

    /// A cylinder about a surface's axis that reaches beyond the solid.
    BRep long_cylinder(const Surface& sf, const Vector& axis, double radius) const {

        const Point foot = sf.origin() + axis * ((middle - sf.origin()).dot(axis) - reach);

        return make_cylinder_along(
            foot,
            axis,
            2.0 * reach,
            radius
        );
    }

    /// Cut along a cylinder.
    Erosion cut_cylinder(int f, const Surface& sf, const Sample& in) {

        const Vector axis = sf.z().normalized();
        const bool full = is_full_turn_face(s, f, axis);
        const bool outer = in.out.dot(off_axis(in.at, sf.origin(), axis)) > 0.0;

        if (outer && sf.radius() <= t + tolerance)
            return drop_round(full);

        if (!full)
            return Erosion::Refused;

        if (!outer) {
            bores.push_back(long_cylinder(sf, axis, sf.radius() + t));

            return Erosion::Cut;
        }

        for (const Point& q : points)
            if (off_axis(q, sf.origin(), axis).magnitude() > sf.radius() + slack)
                return Erosion::Refused;

        return keep_within(long_cylinder(sf, axis, sf.radius() - t));
    }

    /// Cut along a sphere.
    Erosion cut_sphere(const Surface& sf, const Sample& in) {

        const bool outer = in.out.dot(in.at - sf.origin()) > 0.0;

        if (outer && sf.radius() <= t + tolerance)
            return drop_round(s.face_count() == 1);

        for (const Point& q : points)
            if (outer && q.distance(sf.origin()) > sf.radius() + slack)
                return Erosion::Refused;

        double radius;

        if (outer)
            radius = sf.radius() - t;
        else
            radius = sf.radius() + t;

        BRep ball = BRep::create_sphere(radius);
        carry_to(ball, sf.origin());

        if (outer)
            return keep_within(ball);

        bores.push_back(ball);

        return Erosion::Cut;
    }

    /// Whether every point lies within a cone.
    bool within_cone(const Point& apex, const Vector& opens, double slope) const {

        for (const Point& q : points) {
            const double along = (q - apex).dot(opens);
            const double off = ((q - apex) - opens * along).magnitude();

            if (along < -slack || off > std::max(0.0, along) * slope + slack)
                return false;
        }

        return true;
    }

    /// Cut along a cone.
    Erosion cut_cone(int f, const Surface& sf, const Sample& in) {

        const Vector axis = sf.z().normalized();
        const double lean = std::abs(sf.minor());

        if (lean < 1e-7)
            return Erosion::Refused;

        const Point apex = sf.origin() - axis * (sf.radius() / std::tan(sf.minor()));
        const double along = (in.at - apex).dot(axis);

        if (!is_full_turn_face(s, f, axis) || in.out.dot((in.at - apex) - axis * along) <= 0.0)
            return Erosion::Refused;

        const Vector opens = axis * sign_of(along);
        const double slope = std::tan(lean);

        if (!within_cone(apex, opens, slope))
            return Erosion::Refused;

        const Point tip = apex + opens * (t / std::sin(lean));
        const double height = 2.0 * reach;
        const Point base = tip + opens * height;
        BRep cone = BRep::create_cone(height * slope, height);
        stand_along(cone, (tip - base).normalized());
        carry_to(cone, base);

        return keep_within(cone);
    }

    /// Whether every point lies within a torus.
    bool within_torus(const Surface& sf, const Vector& axis) const {

        for (const Point& q : points) {
            const Vector off = off_axis(q, sf.origin(), axis);

            if (off.magnitude() <= 1e-12)
                return false;

            const Point ring = sf.origin() + off.normalized() * sf.radius();

            if (q.distance(ring) > sf.minor() + slack)
                return false;
        }

        return true;
    }

    /// Cut along a torus.
    Erosion cut_torus(const Surface& sf, const Sample& in) {

        const Vector axis = sf.z().normalized();
        const Point ring = sf.origin() +
            off_axis(in.at, sf.origin(), axis).normalized() * sf.radius();

        if (!(in.out.dot(in.at - ring) > 0.0))
            return Erosion::Refused;

        if (sf.minor() <= t + tolerance)
            return drop_round(s.face_count() == 1);

        if (!within_torus(sf, axis))
            return Erosion::Refused;

        BRep torus = BRep::create_torus(sf.radius(), sf.minor() - t);
        stand_along(torus, axis);
        carry_to(torus, sf.origin());

        return keep_within(torus);
    }

    /// Cut along a face.
    Erosion cut(int f) {

        const Surface sf = recognized_face_surface(s, f);
        const std::optional<Sample> in = face_sample(s, f);

        if (!in)
            return Erosion::Refused;

        if (sf.kind() == Surface::Kind::Plane)
            return cut_plane(*in);

        if (sf.kind() == Surface::Kind::Cylinder)
            return cut_cylinder(f, sf, *in);

        if (sf.kind() == Surface::Kind::Sphere)
            return cut_sphere(sf, *in);

        if (sf.kind() == Surface::Kind::Cone)
            return cut_cone(f, sf, *in);

        return cut_torus(sf, *in);
    }

    /// The cavity, without faces where nothing is left, or none where a face cannot be cut.
    std::optional<BRep> build() {

        if (!is_covered())
            return {};

        begin();

        for (int f = 0; f < s.face_count(); ++f) {
            if (open.count(f))
                continue;

            const Erosion step = cut(f);

            if (step == Erosion::Refused)
                return {};

            if (step == Erosion::Emptied || is_empty(cavity))
                return cavity;
        }

        for (const BRep& bore : bores)
            if (!is_empty(cavity))
                cavity = bop_op(cavity, bore, bop::Operation::Difference);

        return cavity;
    }
};

/// The points at least a distance within a solid, or none where its faces cannot be cut one by one.
std::optional<BRep> erosion_cavity(
    const BRep& s,
    const std::set<int>& open,
    double t,
    double tolerance
) {
    return Eroded(
        s,
        open,
        t,
        tolerance
    )
        .build();
}

/// Whether every open face meets its neighbours at convex edges of a right angle or less.
bool square_openings(const BRep& s, const std::set<int>& open) {

    const Creases creases = creases_of(s);
    const std::set<int> convex(creases.convex.begin(), creases.convex.end());

    for (int e = 0; e < s.edge_count(); ++e) {
        if (is_pole(s.m_edges[e]))
            continue;

        const std::vector<BRepRef> faces = s.edge_faces(e);

        if (faces.size() != 2 || open.count(faces[0].index) == open.count(faces[1].index))
            continue;

        if (!convex.count(e))
            return false;

        const Curve c = s.edge_curve(e);
        const std::pair<double, double> t = c.domain();
        const Point p = c.point_at(0.5 * (t.first + t.second));

        if (face_outward_at(s, faces[0].index, p).dot(face_outward_at(s, faces[1].index, p)) > 1e-5)
            return false;
    }

    return true;
}

/// Everything within a distance of a solid's moved faces on its inner side, in parts.
std::vector<BRep> parts_near_inside(
    const BRep& s,
    const std::set<int>& open,
    double t,
    double tolerance
) {

    std::vector<int> concave;

    for (int e : creases_of(s).concave) {
        const std::vector<BRepRef> faces = s.edge_faces(e);

        if (faces.size() == 2 && (!open.count(faces[0].index) || !open.count(faces[1].index)))
            concave.push_back(e);
    }

    std::vector<BRep> parts;

    for (int f = 0; f < s.face_count(); ++f)
        if (!open.count(f))
            parts.push_back(slab(
                s,
                f,
                -t,
                tolerance
            ));

    for (int e : concave)
        parts.push_back(tube(
            s,
            e,
            t,
            tolerance
        ));

    for (int v : concave_corners(s, concave, open))
        parts.push_back(ball_at(s.m_vertices[v].point, t));

    return parts;
}

/// What is left of a solid once each part is taken out in turn.
BRep without_parts(const BRep& s, const std::vector<BRep>& parts) {

    BRep left = s;

    for (const BRep& p : parts) {
        if (is_empty(left))
            break;

        if (boxes_overlap(brep_box(left), brep_box(p)))
            left = bop_op(left, p, bop::Operation::Difference);
    }

    return left;
}

/// The points at least a distance within a solid, cut out of it part by part or all at once.
BRep near_inside_cavity(
    const BRep& s,
    const std::set<int>& open,
    double t,
    double tolerance
) {

    const std::vector<BRep> parts = parts_near_inside(
        s,
        open,
        t,
        tolerance
    );

    try {
        return without_parts(s, parts);
    } catch (const std::exception&) {
    }

    return bop_op(s, union_all(parts), bop::Operation::Difference);
}

// ═══════════════════════════════════════════════════════════════════════════
// Shells and sheets
// ═══════════════════════════════════════════════════════════════════════════
/// Turn the faces of a shell over.
void flip_shell(BRepShell& shell) {
    for (BRepRef& face : shell.faces)
        face.orientation = brep_reverse(face.orientation);
}

/// Add a shell of all faces.
void add_whole_shell(BRep& b, BRepOrientation orientation) {

    std::vector<BRepRef> refs;

    for (int f = 0; f < b.face_count(); ++f)
        refs.push_back({f, orientation});

    b.add_shell(refs);
}

/// A shell of a solid as a solid of its own.
struct ShellBody {
    BRep body; // What the shell encloses.
    bool is_void = false; // Whether it bounds a hollow.
};

/// The shells of a solid, each as a solid of its own.
std::vector<ShellBody> shell_bodies(const BRep& source) {

    require(
        source.solid_count() == 1 && !source.m_solids[0].shells.empty(),
        "Expected single solid"
    );
    std::vector<ShellBody> bodies;

    for (const BRepRef& shell : source.m_solids[0].shells) {
        std::vector<int> faces;

        for (const BRepRef& face : source.m_shells[shell.index].faces)
            faces.push_back(face.index);

        ShellBody part;
        part.body = brep_sew::faces(source, faces);
        part.body.m_solids.clear();
        part.body.add_solid({{0, forward}});
        part.is_void = part.body.volume_exact() < 0.0;

        if (part.is_void)
            flip_shell(part.body.m_shells[0]);

        bodies.push_back(std::move(part));
    }

    return bodies;
}

/// A sheet turned over.
BRep flipped_sheet(const BRep& sheet) {

    BRep out = sheet;

    if (out.m_shells.empty())
        add_whole_shell(out, backward);
    else
        for (BRepShell& shell : out.m_shells)
            flip_shell(shell);

    return out;
}

/// The normal of a face along a line, or none where it turns.
std::optional<Vector> fixed_normal(
    const BRep& sheet,
    int face,
    const Point& p0,
    const Point& p1
) {

    const Surface::Kind kind = recognized_face_surface(sheet, face).kind();
    const bool ruled = kind == Surface::Kind::Plane || kind == Surface::Kind::Cylinder ||
        kind == Surface::Kind::Cone || kind == Surface::Kind::Extrusion;

    if (!ruled)
        return {};

    const Vector n0 = face_outward_at(sheet, face, p0);
    const Vector n1 = face_outward_at(sheet, face, p1);

    if (!along_one_line(n0, n1) || !(n0.dot(n1) > 0.0))
        return {};

    return face_outward_at(sheet, face, p0 + (p1 - p0) * 0.5);
}

/// The normals of the two faces that meet at a crease.
struct CreaseNormals {
    Vector f; // Normal of the first face.
    Vector g; // Normal of the second face.
};

/// The normals along a straight crease; throws a reason where one turns.
CreaseNormals crease_normals(
    const BRep& sheet,
    int f,
    int g,
    const Point& p0,
    const Point& p1,
    std::string_view why
) {

    const std::optional<Vector> nf = fixed_normal(
        sheet,
        f,
        p0,
        p1
    );
    const std::optional<Vector> ng = fixed_normal(
        sheet,
        g,
        p0,
        p1
    );
    require(nf && ng, why);

    return {*nf, *ng};
}

/// Cut a face's slab back at the sharp concave creases of its sheet.
BRep mitre_sheet_slab(
    const BRep& sheet,
    int face,
    BRep face_slab,
    const std::vector<int>& concave,
    double d
) {

    for (int e : concave) {
        const std::vector<BRepRef> faces = sheet.edge_faces(e);

        if (faces.size() != 2 || (faces[0].index != face && faces[1].index != face))
            continue;

        const Curve c = recognized_edge_curve(sheet, e);
        require(c.kind() == Curve::Kind::Line, "Sheet creased to acute wedge along curved edge");
        const std::pair<double, double> t = c.domain();
        const Point p0 = c.point_at(t.first);
        const Point p1 = c.point_at(t.second);
        const CreaseNormals n = crease_normals(
            sheet,
            face,
            face_beside(faces, face),
            p0,
            p1,
            "Sheet acute crease normals turn along edge"
        );

        if (n.f.dot(n.g) >= -1e-6)
            continue;

        const Vector sum = n.f + n.g;
        require(sum.magnitude() > 1e-9, "Sheet folded flat on itself");
        const Vector bisector = sum.normalized();
        const Vector across = (p1 - p0).normalized().cross(bisector).normalized();
        Vector away;

        if (across.dot(n.f) > 0.0)
            away = across;
        else
            away = across * -1.0;

        const double reach = 4.0 * (d / std::max(n.f.dot(bisector), 1e-6) + p0.distance(p1) + 1.0);
        face_slab = bop_op(face_slab, halfspace_box(p0, away, reach), bop::Operation::Difference);
    }

    return face_slab;
}

/// The outline of a sector of a disc.
std::vector<Curve> disc_sector(const Point& centre, const std::array<Point, 3>& rim) {
    return {
        Curve::line(centre, rim[0]),
        brep_sweep::arc(rim[0], rim[1], rim[2]),
        Curve::line(rim[2], centre)
    };
}

/// The sector that rounds a straight crease.
BRep line_crease_sector(
    const Curve& c,
    const CreaseNormals& n,
    double d,
    double tolerance
) {

    const std::pair<double, double> t = c.domain();
    const Point p0 = c.point_at(t.first);
    const Point p1 = c.point_at(t.second);
    const Vector fx = n.f.normalized();
    const Vector fy = (p1 - p0).normalized().cross(fx).normalized();
    const double turn = std::atan2(n.g.dot(fy), n.g.dot(fx));
    double start;

    if (turn >= 0.0)
        start = 0.0;
    else
        start = turn;

    const double sweep = std::abs(turn);
    std::array<Point, 3> rim;

    for (int k = 0; k < 3; ++k) {
        const double a = start + 0.5 * k * sweep;
        rim[k] = p0 + (fx * std::cos(a) + fy * std::sin(a)) * d;
    }

    return brep_sweep::extrude(
        brep_sweep::face(disc_sector(p0, rim), {}, tolerance),
        p1 - p0,
        tolerance
    );
}

/// The sector that rounds a crease along a circle.
BRep circle_crease_sector(
    const BRep& sheet,
    int f,
    int g,
    const Curve& c,
    double d,
    double tolerance
) {

    const std::pair<double, double> t = c.domain();
    const Point o = c.origin();
    const Point p0 = c.point_at(t.first);
    const Vector axis = c.z().normalized();
    const Vector out = off_axis(p0, o, axis).normalized();
    const Frame2 meridian{o, out, axis};
    const Vec2 nf = meridian.vector(face_outward_at(sheet, f, p0));
    const Vec2 ng = meridian.vector(face_outward_at(sheet, g, p0));
    const double af = std::atan2(nf.y, nf.x);
    const double ag = std::atan2(ng.y, ng.x);
    const double turn = rem_euclid(ag - af + pi, tau) - pi;
    double start;

    if (turn >= 0.0)
        start = af;
    else
        start = af + turn;

    const double sweep = std::abs(turn);
    std::array<Point, 3> rim;

    for (int k = 0; k < 3; ++k) {
        const Vec2 p = polar({c.radius(), 0.0}, d, start + 0.5 * k * sweep);
        require(p.x > tolerance, "Rounded circular crease reaches axis");
        rim[k] = meridian.lift(p);
    }

    return turned(
        disc_sector(o + out * c.radius(), rim),
        o,
        axis,
        std::min(t.second - t.first, tau),
        tolerance
    );
}

/// The sector that rounds a convex crease of a sheet.
BRep sheet_crease_sector(
    const BRep& sheet,
    int edge,
    double d,
    double tolerance
) {

    const std::vector<BRepRef> faces = sheet.edge_faces(edge);
    require(faces.size() == 2, "Sheet crease must join two faces");
    const int f = faces[0].index;
    const int g = faces[1].index;
    const Curve c = recognized_edge_curve(sheet, edge);

    if (c.kind() == Curve::Kind::Line) {
        const std::pair<double, double> t = c.domain();
        const Point p0 = c.point_at(t.first);
        const Point p1 = c.point_at(t.second);
        const CreaseNormals n = crease_normals(
            sheet,
            f,
            g,
            p0,
            p1,
            "Rounded straight crease normals turn along edge"
        );

        return line_crease_sector(
            c,
            n,
            d,
            tolerance
        );
    }

    require(c.kind() == Curve::Kind::Circle, "Rounded sheet crease must be a line or circle");

    return circle_crease_sector(
        sheet,
        f,
        g,
        c,
        d,
        tolerance
    );
}

/// Whether an edge starts or ends at a vertex.
bool ends_at(const BRepEdge& edge, int vertex) {
    return edge.start_vertex == vertex || edge.end_vertex == vertex;
}

/// Whether a face has an edge that starts or ends at a vertex.
bool touches(const BRep& b, int face, int vertex) {

    for (const BRepRef& u : face_uses(b, face))
        if (ends_at(b.m_edges[u.index], vertex))
            return true;

    return false;
}

/// Whether a direction is among some already.
bool is_known_direction(const std::vector<Vector>& known, const Vector& n) {

    for (const Vector& m : known)
        if (along_one_line(m, n) && m.dot(n) > 0.0)
            return true;

    return false;
}

/// The normals about a vertex of a sheet, equal ones once.
std::vector<Vector> normals_about(const BRep& sheet, int vertex) {

    const Point p = sheet.m_vertices[vertex].point;
    std::vector<Vector> normals;

    for (int f = 0; f < sheet.face_count(); ++f) {
        if (!touches(sheet, f, vertex))
            continue;

        const Vector n = face_outward_at(sheet, f, p);

        if (!is_known_direction(normals, n))
            normals.push_back(n);
    }

    return normals;
}

/// The way to the others from the plane of two normals, or none where they lie on both sides.
std::optional<Vector> inward_of_pair(const std::vector<Vector>& normals, size_t i, size_t j) {

    const Vector product = normals[i].cross(normals[j]);

    if (product.magnitude() <= 1e-6)
        return {};

    const Vector across = product.normalized();
    bool above = false;
    bool below = false;

    for (size_t k = 0; k < normals.size(); ++k) {
        if (k == i || k == j)
            continue;

        const double side = normals[k].dot(across);
        above = above || side > 1e-6;
        below = below || side < -1e-6;
    }

    if (above && below)
        return {};

    if (below)
        return across * -1.0;

    return across;
}

/// The part of a ball that rounds a convex corner of a sheet.
BRep sheet_corner_ball_sector(const BRep& sheet, int vertex, double d) {

    const Point p = sheet.m_vertices[vertex].point;
    const std::vector<Vector> normals = normals_about(sheet, vertex);
    BRep piece = ball_at(p, d);
    const double reach = 4.0 * (d + 1.0);

    for (size_t i = 0; i < normals.size(); ++i)
        for (size_t j = i + 1; j < normals.size(); ++j) {
            const std::optional<Vector> inward = inward_of_pair(normals, i, j);

            if (inward)
                piece = bop_op(
                    piece,
                    halfspace_box(p, *inward, reach),
                    bop::Operation::Intersection
                );
        }

    return piece;
}

/// Require a rounded corner to lie within the sheet and clear of concave creases.
void check_sheet_corner(const BRep& sheet, int vertex, const std::set<int>& concave) {
    for (int e = 0; e < sheet.edge_count(); ++e)
        if (ends_at(sheet.m_edges[e], vertex))
            require(
                sheet.edge_faces(e).size() == 2 && !concave.count(e),
                "Rounded sheet corner lies on boundary or mixed crease"
            );
}

/// The solid in front of a sheet up to a distance, rounded about its convex creases.
BRep sheet_front_rounded(const BRep& sheet, double d, double tolerance) {

    const Creases creases = creases_of(sheet);
    std::vector<BRep> parts;

    for (int f = 0; f < sheet.face_count(); ++f)
        parts.push_back(mitre_sheet_slab(
            sheet,
            f,
            slab(
                sheet,
                f,
                d,
                tolerance
            ),
            creases.concave,
            d
        ));

    for (int e : creases.convex)
        parts.push_back(sheet_crease_sector(
            sheet,
            e,
            d,
            tolerance
        ));

    const std::set<int> concave(creases.concave.begin(), creases.concave.end());

    for (const std::pair<const int, std::vector<Vector>>& at :
        leaving_directions(sheet, creases.convex)) {
        if (at.second.size() < 2 || runs_on(at.second))
            continue;

        check_sheet_corner(sheet, at.first, concave);
        parts.push_back(sheet_corner_ball_sector(sheet, at.first, d));
    }

    return union_all(std::move(parts));
}

/// Whether a face of a solid lies on a face of a sheet and looks the same way.
bool lies_on_sheet(
    const Surface& sg,
    const Sample& in,
    const BRep& sheet,
    int f,
    double tolerance
) {

    const Surface sf = recognized_face_surface(sheet, f);

    if (sg.kind() == Surface::Kind::Nurbs || sf.kind() == Surface::Kind::Nurbs)
        return false;

    if (sg.coincident(sf, 10.0 * tolerance) == 0)
        return false;

    return in.out.dot(face_outward_at(sheet, f, in.at)) > 1.0 - 1e-5 &&
        sf.distance(in.at) <= 10.0 * tolerance;
}

/// The faces of a solid that lie on a sheet, each with the distance it is to move.
std::map<int, double> moves_off_sheet(
    const BRep& behind,
    const BRep& sheet,
    double d,
    double tolerance
) {

    std::map<int, double> moves;

    for (int g = 0; g < behind.face_count(); ++g) {
        const std::optional<Sample> in = face_sample(behind, g);

        if (!in)
            continue;

        const Surface sg = recognized_face_surface(behind, g);

        for (int f = 0; f < sheet.face_count() && !moves.count(g); ++f)
            if (lies_on_sheet(
                sg,
                *in,
                sheet,
                f,
                tolerance
            ))
                moves[g] = d;
    }

    return moves;
}

/// The solid in front of a sheet up to a distance.
BRep sheet_one_side(
    const BRep& sheet,
    double d,
    bool sharp,
    double tolerance
) {

    if (!sharp || creases_of(sheet).convex.empty())
        return sheet_front_rounded(sheet, d, tolerance);

    const BRep behind = sheet_front_rounded(flipped_sheet(sheet), d, tolerance);
    const std::map<int, double> moves = moves_off_sheet(
        behind,
        sheet,
        d,
        tolerance
    );
    require(!moves.empty(), "Sharp sheet thickening lost sheet faces on backing solid");

    return bop_op(brep_tweak::move(behind, moves, tolerance), behind, bop::Operation::Difference);
}

// ═══════════════════════════════════════════════════════════════════════════
// Right prisms on lines and arcs
// ═══════════════════════════════════════════════════════════════════════════
/// A right prism whose outline has lines and arcs, as its caps and its upper outline.
struct RightPrism {
    const BRep& s; // The solid.
    double tolerance; // Modelling tolerance.
    std::vector<Sample> samples = {}; // A point within every face.
    std::vector<Surface> surfaces = {}; // The surface of every face.
    PrismCaps caps = {}; // The caps and the way up.
    double height = 0.0; // Height.
    Frame2 base = {}; // Frame in the plane of the lower cap.
    std::vector<int> tops = {}; // The faces of the upper cap.
    std::set<int> top_edges = {}; // Edges of the upper cap.
    std::set<int> bot_edges = {}; // Edges of the lower cap.
    std::set<int> inner = {}; // Edges between two pieces of the upper cap.
    std::set<int> top_vertices = {}; // Vertices of the upper cap.

    /// Whether a face stands upright between two caps or lies in the plane of one.
    bool fits(int w, int f, int g) const {

        if (surfaces[w].kind() == Surface::Kind::Cylinder)
            return along_one_line(surfaces[w].z(), samples[f].out);

        if (surfaces[w].kind() != Surface::Kind::Plane)
            return false;

        const double along = samples[w].out.dot(samples[f].out);

        if (std::abs(along) <= 1e-6)
            return true;

        Point level;

        if (along > 0.0)
            level = samples[f].at;
        else
            level = samples[g].at;

        return std::abs(along) >= 1.0 - 1e-6 &&
            std::abs((samples[w].at - level).dot(samples[f].out)) <= tolerance;
    }

    /// Whether two faces are the caps.
    bool are_caps(int f, int g) const {

        if (surfaces[f].kind() != Surface::Kind::Plane ||
            surfaces[g].kind() != Surface::Kind::Plane)
            return false;

        if (!(samples[f].out.dot(samples[g].out) <= -1.0 + 1e-6))
            return false;

        for (int w = 0; w < s.face_count(); ++w)
            if (w != f && w != g && !fits(w, f, g))
                return false;

        return true;
    }

    /// The first two faces that are caps.
    PrismCaps read_caps() const {

        for (int f = 0; f < s.face_count(); ++f)
            for (int g = f + 1; g < s.face_count(); ++g)
                if (are_caps(f, g))
                    return ordered_caps(samples, f, g);

        throw std::runtime_error("Not a right prism");
    }

    /// Take in the edges of a piece of the upper cap.
    void add_top(int f) {

        tops.push_back(f);

        for (const BRepRef& u : face_uses(s, f)) {
            if (!top_edges.insert(u.index).second)
                inner.insert(u.index);

            top_vertices.insert(s.m_edges[u.index].start_vertex);
            top_vertices.insert(s.m_edges[u.index].end_vertex);
        }
    }

    /// Sort the edges into those of the caps and the upright ones.
    void read_edges() {

        for (int f = 0; f < s.face_count(); ++f) {
            const double along = samples[f].out.dot(caps.up);

            if (surfaces[f].kind() != Surface::Kind::Plane || std::abs(along) < 0.5)
                continue;

            if (along > 0.0)
                add_top(f);
            else
                for (const BRepRef& u : face_uses(s, f))
                    bot_edges.insert(u.index);
        }

        for (int e = 0; e < s.edge_count(); ++e) {
            if (s.m_edges[e].degenerated || top_edges.count(e) || bot_edges.count(e))
                continue;

            const Curve c = recognized_edge_curve(s, e);
            require(c.kind() == Curve::Kind::Line, "Non-vertical wall edge");
            const std::pair<double, double> t = c.domain();
            const Vector way = (c.point_at(t.second) - c.point_at(t.first)).normalized();
            require(along_one_line(way, caps.up), "Tilted prism wall edge");
        }
    }

    /// Read the prism; throws where the solid is none.
    void read() {

        for (int f = 0; f < s.face_count(); ++f) {
            samples.push_back(need_sample(s, f, "Missing prism sample"));
            surfaces.push_back(recognized_face_surface(s, f));
        }

        caps = read_caps();
        const Point& top = samples[caps.top].at;
        height = (top - samples[caps.bot].at).dot(caps.up);
        require(height > 2.0 * tolerance, "Degenerate prism height");
        read_edges();
        const Vector x = square_to(caps.up);
        base = {top - caps.up * height, x, caps.up.cross(x)};
    }

    /// Add an edge of the upper cap to its outline.
    void add_edge(int top, const BRepRef& use, std::vector<Seg2>& outline) const {

        require(!s.m_edges[use.index].degenerated, "Degenerate top prism edge");
        const Curve c = recognized_edge_curve(s, use.index);
        const std::pair<double, double> t = c.domain();
        const bool ahead = brep_compose(s.face_orientation(top), use.orientation) == forward;
        Vec2 a = base.point(c.point_at(t.first));
        Vec2 b = base.point(c.point_at(t.second));

        if (!ahead)
            std::swap(a, b);

        if (c.kind() == Curve::Kind::Line) {
            outline.push_back({false, a, b});

            return;
        }

        require(c.kind() == Curve::Kind::Circle, "Non-line/circle prism cap edge");
        const Vec2 centre = base.point(c.origin());
        const double r = c.radius();

        if (a.dist(b) <= 10.0 * tolerance && t.second - t.first >= tau - 1e-4) {
            double way;

            if (ahead)
                way = 1.0;
            else
                way = -1.0;

            const double half = sign_of(c.z().dot(caps.up) * way) * pi;
            const Vec2 right{centre.x + r, centre.y};
            const Vec2 left{centre.x - r, centre.y};
            outline.push_back({true, right, left, centre, r, 0.0, half});
            outline.push_back({true, left, right, centre, r, pi, half});

            return;
        }

        push_split(
            outline,
            arc_past(
                a,
                b,
                centre,
                r,
                base.point(c.point_at(0.5 * (t.first + t.second)))
            )
        );
    }

    /// The outline of the upper cap in the frame of the lower one.
    std::vector<Seg2> outline() const {

        std::vector<Seg2> segments;

        for (int top : tops)
            for (const BRepRef& u : face_uses(s, top))
                if (!inner.count(u.index))
                    add_edge(top, u, segments);

        return segments;
    }
};

/// Let every segment of a loop end where the next one starts.
void close_joints(std::vector<Seg2>& loop) {
    for (size_t k = 0; k < loop.size(); ++k) {
        Seg2& next = loop[(k + 1) % loop.size()];
        const Vec2 joint = (loop[k].b + next.a) * 0.5;
        loop[k].b = joint;
        next.a = joint;
    }
}

/// Twice the area within a loop, below zero for a hole.
double twice_area(const std::vector<Seg2>& loop) {

    double area = 0.0;

    for (const Seg2& s : loop) {
        int count;

        if (s.arc)
            count = 8;
        else
            count = 1;

        for (int k = 0; k < count; ++k)
            area += s.eval(double(k) / count).cross(s.eval(double(k + 1) / count));
    }

    return area;
}

/// The loops that bound everything within a distance of a prism's outline.
std::vector<std::vector<Seg2>> grown_outline(
    const std::vector<Seg2>& outline,
    double d,
    double tolerance
) {

    Offset2D offset(outline, d, tolerance);
    offset.cut();

    for (size_t i = 0; i < offset.cands.size(); ++i)
        for (const Seg2& part : offset.parts(i)) {
            const Vec2 middle = part.eval(0.5);

            if (offset.distance(middle) < d - 5.0 * offset.hit || offset.winding(middle) > pi)
                continue;

            if (!offset.is_kept(part, middle))
                offset.kept.push_back(part);
        }

    require(!offset.kept.empty(), "Empty prism 2D offset");

    return offset.cycles("Prism 2D offset loop open");
}

/// The prism on the grown outline, as high as the prism itself.
BRep grown_core(const RightPrism& prism, double d, double tolerance) {

    std::vector<Curve> outer;
    std::vector<std::vector<Curve>> holes;

    for (std::vector<Seg2>& loop : grown_outline(prism.outline(), d, tolerance)) {
        close_joints(loop);
        std::vector<Curve> curves;

        for (const Seg2& s : loop)
            curves.push_back(lifted(s, prism.base));

        if (!(twice_area(loop) > 0.0)) {
            holes.push_back(curves);
            continue;
        }

        require(outer.empty(), "Multiple outer prism loops");
        outer = curves;
    }

    require(!outer.empty(), "No outer prism loop");
    const BRep core = brep_sweep::extrude(
        brep_sweep::face(outer, holes, tolerance),
        prism.caps.up * prism.height,
        tolerance
    );
    require(core.is_solid(), "Prism core extrusion invalid");

    return core;
}

/// Everything within a distance of a prism's upper cap.
BRep grown_top(
    const RightPrism& prism,
    const std::vector<int>& convex,
    double d,
    double tolerance
) {

    const BRep& s = prism.s;
    std::vector<BRep> parts;

    for (int top : prism.tops)
        parts.push_back(slab(
            s,
            top,
            d,
            tolerance
        ));

    for (int e : convex)
        if (prism.top_edges.count(e))
            parts.push_back(tube(
                s,
                e,
                d,
                tolerance
            ));

    for (int v : convex_corners(s, convex))
        if (prism.top_vertices.count(v))
            parts.push_back(ball_at(s.m_vertices[v].point, d));

    return union_all(std::move(parts));
}

/// The mirror image of a prism's grown upper cap at its lower one.
BRep mirrored_cap(const RightPrism& prism, const BRep& top) {

    const Vector& up = prism.caps.up;
    const Point middle = prism.base.o + up * (0.5 * prism.height);
    const Vector& x = prism.base.x;
    const Vector& y = prism.base.y;
    BRep bot = top;
    bot.transform(
        Xform::frame_to_world(
            middle,
            x,
            y,
            up * -1.0
        ) *
            Xform::world_to_frame(
                middle,
                x,
                y,
                up
            )
    );

    for (BRepShell& shell : bot.m_shells)
        flip_shell(shell);

    require(bot.is_solid(), "Mirrored bottom cap invalid");

    return bot;
}

/// A right prism grown by a distance: a core between two caps, the lower one a mirror image.
BRep right_prism_grown(
    const BRep& s,
    const std::vector<int>& convex,
    double d,
    double tolerance
) {

    const bool single = s.solid_count() == 1 && s.m_solids[0].shells.size() == 1;
    require(single && s.face_count() >= 4, "Not a right prism");
    RightPrism prism{s, tolerance};
    prism.read();
    const BRep core = grown_core(prism, d, tolerance);
    const BRep top = grown_top(
        prism,
        convex,
        d,
        tolerance
    );
    const BRep bot = mirrored_cap(prism, top);

    return solid_with_meta(
        s,
        union_all({core, top, bot}),
        "Grown right prism is not a valid solid"
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Offsets of solids
// ═══════════════════════════════════════════════════════════════════════════
/// Require a valid solid, a finite distance and a positive tolerance.
void check_offset(const BRep& source, double distance, double tolerance) {
    if (!std::isfinite(distance) || !std::isfinite(tolerance) || tolerance <= 0.0 ||
        !source.is_valid() || !source.is_solid())
        throw std::invalid_argument(
            "Solid offset requires valid solid, finite distance and positive tolerance"
        );
}

/// Whether a solid is a torus whose hole closes when it is grown.
bool closes_torus_hole(const BRep& source, double distance, double tolerance) {

    if (!(distance > 0.0) || source.face_count() != 1)
        return false;

    const Surface sf = recognized_face_surface(source, 0);

    return sf.kind() == Surface::Kind::Torus &&
        sf.minor() + distance >= sf.radius() - 10.0 * tolerance;
}

/// The offset by moved faces and rounded edges, or none where that builds no solid.
std::optional<BRep> rounded_offset(const BRep& source, double distance, double tolerance) {

    try {
        const BRep res = moved_and_rounded(
            source,
            {},
            distance,
            true,
            tolerance
        );

        if (is_body(res))
            return with_meta(source, res);
    } catch (const std::exception&) {
    }

    return {};
}

/// Everything within a distance of a solid, united from slabs, tubes and balls.
BRep minkowski_sum(
    const BRep& source,
    const std::vector<int>& convex,
    double distance,
    double tolerance
) {

    std::vector<BRep> parts = {source};

    for (int f = 0; f < source.face_count(); ++f)
        parts.push_back(slab(
            source,
            f,
            distance,
            tolerance
        ));

    for (int e : convex)
        parts.push_back(tube(
            source,
            e,
            distance,
            tolerance
        ));

    for (int v : convex_corners(source, convex))
        parts.push_back(ball_at(source.m_vertices[v].point, distance));

    return solid_with_meta(
        source,
        union_all(std::move(parts)),
        "Minkowski offset could not construct a valid solid"
    );
}

/// A solid grown by a distance where moving its faces failed.
BRep grown_by_parts(const BRep& source, double distance, double tolerance) {

    const std::vector<int> convex = creases_of(source).convex;

    try {
        return right_prism_grown(
            source,
            convex,
            distance,
            tolerance
        );
    } catch (const std::exception&) {
    }

    return minkowski_sum(
        source,
        convex,
        distance,
        tolerance
    );
}

/// A solid shrunk by a distance where moving its faces failed.
BRep shrunk_by_cuts(const BRep& source, double t, double tolerance) {

    std::optional<BRep> cavity = erosion_cavity(
        source,
        {},
        t,
        tolerance
    );

    if (!cavity)
        cavity = near_inside_cavity(
            source,
            {},
            t,
            tolerance
        );

    return solid_with_meta(source, *cavity, "BRep offset erodes the solid to an empty result");
}

/// The offset of a solid with one shell.
BRep offset_one_shell(
    const BRep& source,
    double distance,
    double tolerance,
    bool sharp
) {

    if (sharp)
        return solid_with_meta(
            source,
            moved_and_rounded(
                source,
                {},
                distance,
                false,
                tolerance
            ),
            "Sharp offset produced invalid solid"
        );

    if (closes_torus_hole(source, distance, tolerance)) {
        const BRep torus = torus_parallel_solid(
            recognized_face_surface(source, 0),
            distance,
            tolerance
        );

        return solid_with_meta(source, torus, "Horn/spindle torus offset is not a valid solid");
    }

    const std::optional<BRep> rounded = rounded_offset(source, distance, tolerance);

    if (rounded)
        return *rounded;

    if (distance < 0.0)
        return shrunk_by_cuts(source, -distance, tolerance);

    return grown_by_parts(source, distance, tolerance);
}

/// A hollow of a solid that grows, shrunk by the distance, or none where it closes.
std::optional<BRep> shrunk_hollow(
    const BRep& hollow,
    double distance,
    double tolerance,
    bool sharp
) {

    try {
        check_offset(hollow, -distance, tolerance);
        const BRep shrunk = offset_one_shell(
            hollow,
            -distance,
            tolerance,
            sharp
        );

        if (!is_empty(shrunk))
            return shrunk;
    } catch (const std::exception&) {
    }

    return {};
}

/// The place of the only shell that bounds no hollow.
size_t outer_shell(const std::vector<ShellBody>& shells) {

    size_t outer = shells.size();

    for (size_t i = 0; i < shells.size(); ++i) {
        if (shells[i].is_void)
            continue;

        require(outer == shells.size(), "Multiple outer shells in solid");
        outer = i;
    }

    require(outer < shells.size(), "Solid has no outer shell");

    return outer;
}

/// The offset of a solid with hollows: the outer shell's less the hollows'.
BRep offset_shells(
    const BRep& source,
    double distance,
    double tolerance,
    bool sharp
) {

    const std::vector<ShellBody> shells = shell_bodies(source);
    const size_t outer = outer_shell(shells);
    check_offset(shells[outer].body, distance, tolerance);
    BRep res = offset_one_shell(
        shells[outer].body,
        distance,
        tolerance,
        sharp
    );

    for (size_t i = 0; i < shells.size(); ++i) {
        if (i == outer)
            continue;

        const BRep& hollow = shells[i].body;

        if (distance > 0.0) {
            const std::optional<BRep> shrunk = shrunk_hollow(
                hollow,
                distance,
                tolerance,
                sharp
            );

            if (shrunk)
                res = bop_op(res, *shrunk, bop::Operation::Difference);
        } else {
            check_offset(hollow, -distance, tolerance);
            res = bop_op(
                res,
                offset_one_shell(
                    hollow,
                    -distance,
                    tolerance,
                    sharp
                ),
                bop::Operation::Difference
            );
        }
    }

    return solid_with_meta(source, res, "Offset eroded hollow solid completely");
}

// ═══════════════════════════════════════════════════════════════════════════
// Walls left round a cavity
// ═══════════════════════════════════════════════════════════════════════════
/// A solid less a cavity, the solid itself where that is empty, or none where no solid is left.
std::optional<BRep> less_cavity(const BRep& source, const BRep& cavity) {

    if (is_empty(cavity))
        return source;

    const BRep res = bop_op(source, cavity, bop::Operation::Difference);

    if (!is_body(res))
        return {};

    return with_meta(source, res);
}

/// A solid less a cavity; throws a reason where no solid is left.
BRep need_less_cavity(const BRep& source, const BRep& cavity, std::string_view why) {

    const std::optional<BRep> res = less_cavity(source, cavity);
    require(res.has_value(), why);

    return *res;
}

/// Require a valid solid, a finite thickness other than zero and a positive tolerance.
void check_hollow(const BRep& source, double thickness, double tolerance) {

    const bool finite = std::isfinite(tolerance) && tolerance > 0.0 && std::isfinite(thickness) &&
        thickness != 0.0;

    if (!finite || !source.is_valid() || !source.is_solid())
        throw std::invalid_argument(
            "Hollowing requires a valid solid, finite nonzero thickness and positive tolerance"
        );
}

/// The open faces as a set; throws where one is not a face of the solid.
std::set<int> open_faces(const BRep& source, const std::vector<int>& openings) {

    const std::set<int> open(openings.begin(), openings.end());

    for (int f : open)
        if (f < 0 || f >= source.face_count())
            throw std::out_of_range("Hollowing face index is out of range");

    return open;
}

/// A wall round a solid outside its faces but the open ones.
BRep walled_outward(
    const BRep& source,
    const std::set<int>& open,
    double t,
    bool sharp,
    double tolerance
) {

    const BRep outer = moved_and_rounded(
        source,
        open,
        t,
        !sharp,
        tolerance
    );

    return solid_with_meta(
        source,
        bop_op(outer, source, bop::Operation::Difference),
        "Outward shell did not produce a valid solid"
    );
}

/// A solid hollowed by moving its faces in, or none where that fails.
std::optional<BRep> hollowed_by_move(
    const BRep& source,
    const std::set<int>& open,
    double t,
    bool round_edges,
    double tolerance
) {
    try {
        return less_cavity(
            source,
            moved_and_rounded(
                source,
                open,
                -t,
                round_edges,
                tolerance
            )
        );
    } catch (const std::exception&) {
        return {};
    }
}

/// The wall of a part of a torus open at both ends, or none for another solid.
std::optional<BRep> open_torus_wall(
    const BRep& source,
    const std::set<int>& open,
    double t,
    double tolerance
) {

    if (source.face_count() != 3 || open.size() != 2)
        return {};

    int wall = 0;

    while (open.count(wall))
        ++wall;

    if (recognized_face_surface(source, wall).kind() != Surface::Kind::Torus ||
        !square_openings(source, open))
        return {};

    try {
        const BRep res = slab(
            source,
            wall,
            -t,
            tolerance
        );

        if (is_body(res))
            return with_meta(source, res);
    } catch (const std::exception&) {
    }

    return {};
}

/// Whether a concave edge lies between two faces that are not open.
bool has_closed_concave_edge(const BRep& s, const std::set<int>& open) {

    for (int e : creases_of(s).concave) {
        const std::vector<BRepRef> faces = s.edge_faces(e);

        if (faces.size() == 2 && !open.count(faces[0].index) && !open.count(faces[1].index))
            return true;
    }

    return false;
}

/// A solid hollowed from its open faces, the cavity's concave edges rounded.
BRep hollowed_round(
    const BRep& source,
    const std::set<int>& open,
    double t,
    double tolerance
) {

    const std::optional<BRep> moved = hollowed_by_move(
        source,
        open,
        t,
        true,
        tolerance
    );

    if (moved)
        return *moved;

    require(
        square_openings(source, open),
        "Rounded inward shell opening meets wall at obtuse angle"
    );

    if (!has_closed_concave_edge(source, open)) {
        const std::optional<BRep> cavity = erosion_cavity(
            source,
            open,
            t,
            tolerance
        );
        std::optional<BRep> res;

        if (cavity)
            res = less_cavity(source, *cavity);

        if (res)
            return *res;
    }

    return need_less_cavity(
        source,
        near_inside_cavity(
            source,
            open,
            t,
            tolerance
        ),
        "Rounded inward shell produced invalid solid"
    );
}

/// A solid hollowed from its open faces, the cavity's edges left sharp.
BRep hollowed_sharp(
    const BRep& source,
    const std::set<int>& open,
    double t,
    double tolerance
) {

    const std::optional<BRep> moved = hollowed_by_move(
        source,
        open,
        t,
        false,
        tolerance
    );

    if (moved)
        return *moved;

    const std::optional<BRep> cavity = erosion_cavity(
        source,
        open,
        t,
        tolerance
    );

    if (cavity)
        return need_less_cavity(source, *cavity, "Analytic inward shell produced invalid solid");

    require(square_openings(source, open), "Inward shell opening meets wall at obtuse angle");

    return need_less_cavity(
        source,
        near_inside_cavity(
            source,
            open,
            t,
            tolerance
        ),
        "Inward shell produced invalid solid"
    );
}

// ═══════════════════════════════════════════════════════════════════════════
// Thick sheets
// ═══════════════════════════════════════════════════════════════════════════
/// Whether every edge of a sheet lies between two faces.
bool is_closed_sheet(const BRep& sheet) {

    for (int e = 0; e < sheet.edge_count(); ++e)
        if (!sheet.m_edges[e].degenerated && sheet.edge_faces(e).size() != 2)
            return false;

    return true;
}

/// A solid shrunk by a distance, itself for none, or nothing where it closes.
std::optional<BRep> shrunk_core(
    const BRep& base,
    double by,
    double tolerance,
    bool sharp
) {

    if (!(by > tolerance))
        return base;

    try {
        const BRep inner = offset_solid(
            base,
            -by,
            tolerance,
            sharp
        );

        if (!is_empty(inner))
            return inner;
    } catch (const std::exception&) {
    }

    return {};
}

/// A sheet without a rim made thick: what it encloses grown, less the same shrunk.
BRep thick_closed_sheet(
    const BRep& sheet,
    double front,
    double back,
    bool sharp,
    double tolerance
) {

    BRep base = sheet;

    if (base.m_shells.empty())
        add_whole_shell(base, forward);

    base.add_solid({{0, forward}});
    double out = front;
    double in = back;

    if (base.volume_exact() < 0.0) {
        flip_shell(base.m_shells[0]);
        std::swap(out, in);
    }

    require(base.is_solid(), "Closed sheet does not bound a valid solid");
    BRep res = base;

    if (out > tolerance)
        res = offset_solid(
            base,
            out,
            tolerance,
            sharp
        );

    const std::optional<BRep> inner = shrunk_core(
        base,
        in,
        tolerance,
        sharp
    );

    if (inner)
        res = bop_op(res, *inner, bop::Operation::Difference);

    return solid_with_meta(sheet, res, "Closed sheet thickening produced invalid solid");
}

/// A sheet with a rim made thick on each side in turn.
BRep thick_creased_sheet(
    const BRep& sheet,
    double front,
    double back,
    bool sharp,
    double tolerance
) {

    std::vector<BRep> sides;

    if (front > tolerance)
        sides.push_back(sheet_one_side(
            sheet,
            front,
            sharp,
            tolerance
        ));

    if (back > tolerance)
        sides.push_back(sheet_one_side(
            flipped_sheet(sheet),
            back,
            sharp,
            tolerance
        ));

    BRep res = sides[0];

    if (sides.size() == 2)
        res = bop_op(sides[0], sides[1], bop::Operation::Union);

    return solid_with_meta(sheet, res, "Sheet thickening did not construct a valid closed solid");
}

/// A face made thick on one side, or none where that builds no solid.
std::optional<BRep> thick_face_one_side(const BRep& sheet, double by, double tolerance) {

    try {
        const BRep res = slab(
            sheet,
            0,
            by,
            tolerance
        );

        if (res.is_solid())
            return with_meta(sheet, res);
    } catch (const std::exception&) {
    }

    try {
        const BRep res = brep_thicken::face(sheet, by, tolerance);

        if (res.is_solid())
            return res;
    } catch (const std::exception&) {
    }

    return {};
}

/// A flat face made thick on both sides.
BRep thick_flat_face(
    const BRep& sheet,
    double front,
    double back,
    double tolerance
) {

    const Vector out = need_sample(sheet, 0, "Planar face has no interior").out;
    BRep base = sheet;
    base.transform(Xform::translation(-out[0] * back, -out[1] * back, -out[2] * back));

    return brep_sweep::extrude(base, out * (front + back), tolerance);
}

/// A flat or round face made thick on both sides, or none where that builds no solid.
std::optional<BRep> thick_face_both_sides(
    const BRep& sheet,
    double front,
    double back,
    double tolerance
) {

    const Surface sf = recognized_face_surface(sheet, 0);

    try {
        BRep res;

        if (sf.kind() == Surface::Kind::Plane)
            res = thick_flat_face(
                sheet,
                front,
                back,
                tolerance
            );
        else if (turns(sf))
            res = turned_slab(
                sheet,
                0,
                sf,
                front,
                tolerance,
                back
            );

        if (res.is_solid())
            return with_meta(sheet, res);
    } catch (const std::exception&) {
    }

    return {};
}

/// A sheet of one face made thick, or none where that builds no solid.
std::optional<BRep> thick_face(
    const BRep& sheet,
    double front,
    double back,
    double tolerance
) {

    if (front > tolerance && back > tolerance)
        return thick_face_both_sides(
            sheet,
            front,
            back,
            tolerance
        );

    double by;

    if (front > tolerance)
        by = front;
    else
        by = -back;

    return thick_face_one_side(sheet, by, tolerance);
}

// ═══════════════════════════════════════════════════════════════════════════
// Slabs and tubes
// ═══════════════════════════════════════════════════════════════════════════
/// The slab on a face that turns about an axis, or none where that fails.
std::optional<BRep> round_face_slab(
    const BRep& brep,
    int face,
    const Surface& sf,
    double by,
    double tolerance
) {
    try {
        return turned_slab(
            brep,
            face,
            sf,
            by,
            tolerance
        );
    } catch (const std::exception&) {
        return {};
    }
}

/// The slab on a face swept along a line or about an axis, or none where that fails.
std::optional<BRep> swept_face_slab(
    const BRep& brep,
    int face,
    double by,
    double tolerance
) {

    const std::optional<Extruded> extruded = detect_extrusion(stored_surface(brep, face));

    if (extruded) {
        try {
            return extruded_slab(
                brep,
                face,
                *extruded,
                by,
                tolerance
            );
        } catch (const std::exception&) {
        }
    }

    const std::optional<Revolved> revolved = detect_revolution(stored_surface(brep, face));

    if (revolved) {
        try {
            return revolved_slab(
                brep,
                face,
                *revolved,
                by,
                tolerance
            );
        } catch (const std::exception&) {
        }
    }

    return {};
}

/// Greatest curvature of a curve at 65 places.
double greatest_curvature(const Curve& c) {

    const std::pair<double, double> t = c.domain();
    double greatest = 0.0;

    for (int k = 0; k <= 64; ++k) {
        const std::vector<Vector> dv = c.evaluate(t.first + (t.second - t.first) * k / 64.0, 2);
        const double speed = dv[1].magnitude();

        if (speed > 1e-12)
            greatest = std::max(greatest, dv[1].cross(dv[2]).magnitude() / (speed * speed * speed));
    }

    return greatest;
}

/// The tube about a circle or a part of one.
BRep tube_about_circle(const Curve& c, double radius, double tolerance) {

    const std::pair<double, double> t = c.domain();
    const Point o = c.origin();
    const Vector z = c.z().normalized();
    const double major = c.radius();
    const double angle = std::min(t.second - t.first, tau);
    const Vector out = off_axis(c.point_at(t.first), o, z).normalized();

    if (major > radius + 10.0 * tolerance)
        return turned(
            {Curve::circle(
                o + out * major,
                out,
                z,
                radius
            )},
            o,
            z,
            angle,
            tolerance
        );

    return closed_torus(
        {o, out, z},
        major,
        radius,
        angle,
        tolerance
    );
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Public functions
// ═══════════════════════════════════════════════════════════════════════════

bool face_interior_sample(
    const BRep& brep,
    int face,
    Point& point,
    Vector& outward
) {

    const std::optional<Sample> sample = face_sample(brep, face);

    if (!sample)
        return false;

    point = sample->at;
    outward = sample->out;

    return true;
}

BRep slab(
    const BRep& brep,
    int face,
    double by,
    double tolerance
) {

    require(
        face >= 0 && face < brep.face_count() && std::isfinite(by) && std::abs(by) > tolerance,
        "Invalid face or slab thickness"
    );
    const Surface sf = recognized_face_surface(brep, face);

    if (sf.kind() == Surface::Kind::Plane) {
        const Sample inside = need_sample(brep, face, "Planar face has no interior");

        return brep_sweep::extrude(brep_sew::faces(brep, {face}), inside.out * by, tolerance);
    }

    std::optional<BRep> swept;

    if (turns(sf))
        swept = round_face_slab(
            brep,
            face,
            sf,
            by,
            tolerance
        );
    else
        swept = swept_face_slab(
            brep,
            face,
            by,
            tolerance
        );

    if (swept)
        return *swept;

    return brep_thicken::face(brep_sew::faces(brep, {face}), by, tolerance);
}

BRep tube(
    const BRep& brep,
    int edge,
    double radius,
    double tolerance
) {

    require(
        edge >= 0 && edge < brep.edge_count() && !is_pole(brep.m_edges[edge]),
        "Tube requires non-degenerate edge"
    );
    require(radius > tolerance, "Tube radius must exceed tolerance");
    const Curve c = recognized_edge_curve(brep, edge);
    const std::pair<double, double> t = c.domain();

    if (c.kind() == Curve::Kind::Line) {
        const Point p0 = c.point_at(t.first);
        const Point p1 = c.point_at(t.second);

        return make_cylinder_along(
            p0,
            p1 - p0,
            p0.distance(p1),
            radius
        );
    }

    if (c.kind() == Curve::Kind::Circle)
        return tube_about_circle(c, radius, tolerance);

    require(
        radius * greatest_curvature(c) < 1.0 - 1e-4,
        "Tube pipe folds past spine radius of curvature"
    );
    const Vector along = c.evaluate(t.first, 1)[1].normalized();
    const Vector x = square_to(along);
    const Curve ring = Curve::circle(
        c.point_at(t.first),
        x,
        along.cross(x),
        radius
    );

    return brep_sweep::along(
        brep_sweep::face({ring}, {}, tolerance),
        {c},
        tolerance,
        false
    );
}

BRep offset_solid(
    const BRep& source,
    double distance,
    double tolerance,
    bool sharp
) {

    check_offset(source, distance, tolerance);

    if (distance == 0.0)
        return source;

    if (source.solid_count() == 1 && source.m_solids[0].shells.size() > 1)
        return offset_shells(
            source,
            distance,
            tolerance,
            sharp
        );

    return offset_one_shell(
        source,
        distance,
        tolerance,
        sharp
    );
}

BRep hollow_solid(
    const BRep& source,
    const std::vector<int>& openings,
    double thickness,
    double tolerance,
    bool sharp
) {

    check_hollow(source, thickness, tolerance);
    const std::set<int> open = open_faces(source, openings);

    if (open.empty())
        return offset_solid(
            source,
            thickness,
            tolerance,
            sharp
        );

    const double t = std::abs(thickness);

    if (thickness > 0.0)
        return walled_outward(
            source,
            open,
            t,
            sharp,
            tolerance
        );

    const std::optional<BRep> torus = open_torus_wall(
        source,
        open,
        t,
        tolerance
    );

    if (torus)
        return *torus;

    if (sharp)
        return hollowed_sharp(
            source,
            open,
            t,
            tolerance
        );

    return hollowed_round(
        source,
        open,
        t,
        tolerance
    );
}

BRep thicken_sheet(
    const BRep& sheet,
    double front,
    double back,
    bool sharp,
    double tolerance
) {

    if (!sheet.is_valid() || sheet.face_count() == 0 || sheet.solid_count() != 0)
        throw std::invalid_argument("Sheet thickening requires a valid non-solid sheet");

    const bool finite = std::isfinite(front) && std::isfinite(back) && std::isfinite(tolerance);

    if (!finite || front < 0.0 || back < 0.0 || tolerance <= 0.0 || front + back <= 2.0 * tolerance)
        throw std::invalid_argument(
            "Sheet thickening requires non-negative thicknesses above tolerance"
        );

    if (is_closed_sheet(sheet))
        return thick_closed_sheet(
            sheet,
            front,
            back,
            sharp,
            tolerance
        );

    if (sheet.face_count() == 1) {
        const std::optional<BRep> thick = thick_face(
            sheet,
            front,
            back,
            tolerance
        );

        if (thick)
            return *thick;
    }

    return thick_creased_sheet(
        sheet,
        front,
        back,
        sharp,
        tolerance
    );
}

BRep grown_convex_polyhedron(const BRep& source, double distance, double tolerance) {

    for (int f = 0; f < source.face_count(); ++f)
        require(
            recognized_face_surface(source, f).kind() == Surface::Kind::Plane,
            "Not an all-planar polyhedron"
        );

    return with_meta(source, grown_polytope_or_drilled(source, distance, tolerance));
}

}
