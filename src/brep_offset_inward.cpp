#include "brep_offset_inward.h"
#include "brep_assemble.h"
#include "brep_section.h"
#include "curve_intersection.h"
#include "curve_surface_intersection.h"
#include "split.h"
#include "nurbs_coincidence.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <string_view>

namespace laika_cpp::brep_offset {

namespace {

constexpr BRepOrientation Forward = BRepOrientation::Forward;
constexpr BRepOrientation Reversed = BRepOrientation::Reversed;
constexpr double Epsilon = std::numeric_limits<double>::epsilon();
constexpr double SectionGap = 1e-6;

/// Throw a message where a condition fails.
void require(bool condition, std::string_view message) {
    if (!condition)
        throw std::runtime_error(std::string(message));
}

/// Whether a list holds a value.
bool contains(const std::vector<int>& values, int value) {
    return std::find(values.begin(), values.end(), value) != values.end();
}

/// A vector scaled to unit length.
Vector unit(const Vector& vector) {

    const double length = std::hypot(vector[0], vector[1], vector[2]);
    require(std::isfinite(length) && length > 0.0, "Undefined inward differential direction");

    return vector / length;
}

/// Unit normal of a surface.
Vector normal(const NurbsSurface& surface, const Point& uv) {

    const std::vector<Vector> derivatives = surface.evaluate(uv[0], uv[1], 1);
    const Vector area = unit(derivatives[2]).cross(unit(derivatives[1]));
    require(
        area.magnitude_squared() > 16384.0 * Epsilon * Epsilon,
        "Singular inward support normal"
    );

    return unit(area);
}

// ═══════════════════════════════════════════════════════════════════════════
// Support graph
// ═══════════════════════════════════════════════════════════════════════════

/// The use of an edge by a displaced face.
struct Use {
    int face; // Place in the displaced faces.
    BRepOrientation orientation; // Orientation in the original wire.
};

/// The curve two displaced faces share.
struct Section {
    bool valid = false; // Whether it is known.
    bool tangent = false; // Whether the faces touch along it.
    NurbsCurve world; // In space.
    std::array<NurbsCurve, 2> pcurves; // In parameters of each face.
    std::array<std::vector<double>, 2> events; // Parameters observed at each end.
    std::array<double, 2> cuts{}; // Parameter settled at each end.
};

/// The displaced faces with the sections and vertices between them.
struct Context {
    const BRep& source; // Original solid.
    std::vector<OffsetFace>& faces; // Displaced faces, then tubes.
    double distance; // Offset distance.
    double tolerance; // Distance allowed.
    std::string stage = "input topology"; // Stage at work.
    int edge = -1; // Edge at work.
    int vertex = -1; // Vertex at work.
    int active_face = -1; // Displaced face at work.
    std::vector<std::vector<Use>> uses{}; // The two uses of each edge.
    std::vector<std::vector<int>> vertices{}; // Edges at each vertex.
    std::vector<std::vector<int>> face_edges{}; // Edges around each face.
    std::vector<Section> sections{}; // Section of each edge.
    std::vector<Point> points{}; // Position of each vertex.
    std::vector<std::array<int, 2>> ends{}; // Vertices of each edge.
    std::vector<std::pair<int, int>> tangent_pairs{}; // Side and rim that touch at each vertex.
    std::vector<std::map<int, int>> boundary_sections{}; // Section on each border of a face.
    std::map<std::pair<int, int>, std::array<double, 2>>
        border_ranges{}; // Section ends on a border.

    /// The surface of a displaced face.
    const NurbsSurface& surface(int face) const {

        const BRep& brep = faces[face].brep;

        return brep.m_surfaces[brep.m_faces[0].surface_index].nurbs();
    }

    /// Place of a face among the two uses of an edge.
    int side(int edge_index, int face) const {

        for (int i = 0; i < 2; ++i)
            if (uses[edge_index][i].face == face)
                return i;

        throw std::runtime_error("Section lacks its expected incident face");
    }

    /// The section of an edge in parameters of a face.
    const NurbsCurve& pcurve(int edge_index, int face) const {
        return sections[edge_index].pcurves[side(edge_index, face)];
    }

    /// Largest sine at which two normals count as parallel.
    double angular() const {
        return std::min(0.01, tolerance / std::abs(distance));
    }
};

/// Whether a section still has to be cut into a face, not being one of its borders.
bool needs_arrangement_cut(const Context& context, int face, int section) {

    if (!context.sections[section].tangent)
        return true;

    for (const std::pair<const int, int>& boundary : context.boundary_sections[face])
        if (boundary.second == section)
            return false;

    return true;
}

/// Add the face at work and its cuts to an error.
void add_arrangement(InwardError& error, const Context& context) {

    const int face = context.active_face;
    error.source_face = context.faces[face].source;
    error.support_index = face;
    error.arrangement_tolerance = context.tolerance * 0.5;
    error.arrangement_support = context.faces[face].brep;

    for (int edge : context.face_edges[face])
        if (needs_arrangement_cut(context, face, edge)) {
            const NurbsCurve& world = context.sections[edge].world;
            error.arrangement_cuts.push_back({world, context.pcurve(edge, face), edge});
        }
}

/// The state of a join as an error.
InwardError diagnostic(const Context& context, const std::exception& error) {

    InwardError result(
        std::string(error.what()) + "; inward stage " + context.stage + "; source edge " +
            std::to_string(context.edge) + "; source vertex " + std::to_string(context.vertex)
    );
    result.stage = context.stage;
    result.source_edge = context.edge;
    result.source_vertex = context.vertex;

    if (context.active_face >= 0)
        add_arrangement(result, context);

    for (size_t i = 0; i < context.faces.size(); ++i)
        if (context.faces[i].brep.face_count() == 1 && context.faces[i].brep.is_valid()) {
            result.source_faces.push_back(context.faces[i].source);
            result.surfaces.push_back(context.surface(static_cast<int>(i)));
        }

    for (size_t edge = 0; edge < context.sections.size(); ++edge)
        if (context.sections[edge].valid) {
            result.section_edges.push_back(static_cast<int>(edge));
            result.curves.push_back(context.sections[edge].world);
            result.first_pcurves.push_back(context.sections[edge].pcurves[0]);
            result.second_pcurves.push_back(context.sections[edge].pcurves[1]);
        }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Input topology
// ═══════════════════════════════════════════════════════════════════════════

/// Size the tables of a join by the original edges, vertices and faces.
void size_tables(Context& context) {

    const BRep& source = context.source;
    context.uses.resize(source.edge_count());
    context.vertices.resize(source.vertex_count());
    context.face_edges.resize(context.faces.size());
    context.sections.resize(source.edge_count());
    context.points.resize(source.vertex_count());
    context.tangent_pairs.resize(source.vertex_count(), {-1, -1});
    context.boundary_sections.resize(context.faces.size());

    for (const BRepEdge& edge : source.m_edges)
        context.ends.push_back({edge.start_vertex, edge.end_vertex});
}

/// Whether a shell holds a face.
bool holds_face(const BRepShell& shell, int face) {

    for (const BRepRef& use : shell.faces)
        if (use.index == face)
            return true;

    return false;
}

/// Record which displaced faces use each original edge.
void collect_topology(Context& context) {

    const BRep& source = context.source;
    const bool is_one_shell = source.is_valid() && source.is_solid() && source.solid_count() == 1 &&
        source.m_solids[0].shells.size() == 1;
    require(is_one_shell, "Inward joins require one closed source shell");
    const BRepShell& shell = source.m_shells[source.m_solids[0].shells[0].index];
    require(context.faces.size() == shell.faces.size(), "Inward joins require every source face");
    size_tables(context);
    std::set<int> visited;

    for (int i = 0; i < static_cast<int>(context.faces.size()); ++i) {
        const OffsetFace& displaced = context.faces[i];
        const int index = displaced.source;
        const bool is_new = index >= 0 && index < source.face_count() &&
            visited.insert(index).second;
        require(is_new, "Repeated or invalid inward source face");
        require(holds_face(shell, index), "Displaced face is outside the selected source shell");
        require(
            displaced.brep.is_valid() && displaced.brep.face_count() == 1,
            "Inward construction requires one valid displaced face per source face"
        );
        const BRepFace& face = source.m_faces[index];
        require(
            face.wires.size() == 1,
            "Inward construction requires one outer wire per source face"
        );
        const BRepOrientation orientation = source.face_orientation(index);
        require(
            orientation == Forward || orientation == Reversed,
            "Unsupported inward face orientation"
        );

        for (const BRepRef& edge : source.wire_edges(face.wires[0])) {
            require(
                edge.orientation == Forward || edge.orientation == Reversed,
                "Unsupported inward edge orientation"
            );
            context.uses[edge.index].push_back({i, edge.orientation});
            context.face_edges[i].push_back(edge.index);
        }
    }
}

/// Orientation of an edge use in its shell.
BRepOrientation shell_orientation(const Context& context, const Use& use) {

    const int face = context.faces[use.face].source;

    return brep_compose(context.source.face_orientation(face), use.orientation);
}

/// Require every displaced face to be reached from the first across shared edges.
void require_connected(const Context& context) {

    std::vector<bool> reached(context.faces.size(), false);
    reached[0] = true;

    for (size_t pass = 0; pass < context.faces.size(); ++pass)
        for (const std::vector<Use>& edge : context.uses)
            if (!edge.empty() && (reached[edge[0].face] || reached[edge[1].face])) {
                reached[edge[0].face] = true;
                reached[edge[1].face] = true;
            }

    const bool is_connected = std::find(reached.begin(), reached.end(), false) == reached.end();
    require(is_connected, "Inward joins require a connected shell");
}

/// Require two faces at every edge, one edge per face pair and three edges at every vertex.
void validate_incidence(Context& context) {

    std::set<std::pair<int, int>> pairs;

    for (int edge = 0; edge < context.source.edge_count(); ++edge) {
        const std::vector<Use>& uses = context.uses[edge];

        if (uses.empty())
            continue;

        const BRepEdge& source = context.source.m_edges[edge];
        const bool is_plain = uses.size() == 2 && uses[0].face != uses[1].face &&
            !source.degenerated && source.start_vertex != source.end_vertex;
        require(is_plain, "Inward joins require distinct two-face edges without seams or poles");
        const bool is_new = pairs.insert(std::minmax(uses[0].face, uses[1].face)).second;
        require(is_new, "Inward joins currently require one source edge per adjacent face pair");

        for (int vertex : {source.start_vertex, source.end_vertex})
            context.vertices[vertex].push_back(edge);

        const BRepOrientation first = shell_orientation(context, uses[0]);
        const BRepOrientation second = shell_orientation(context, uses[1]);
        require(first != second, "Inward source edge uses have inconsistent orientation");
    }

    for (const std::vector<int>& edges : context.vertices)
        require(
            edges.empty() || edges.size() == 3,
            "Inward joins currently require valence-three vertices"
        );

    require_connected(context);
}

// ═══════════════════════════════════════════════════════════════════════════
// Source edges
// ═══════════════════════════════════════════════════════════════════════════

/// Outward normal of an original face at a fraction of the edge at work.
Vector source_normal(const Context& context, const Use& use, double parameter) {

    const int face = context.faces[use.face].source;
    const BRep& source = context.source;
    const int index = source.pcurve_index(context.edge, face, use.orientation);
    require(index >= 0, "Inward source edge lacks an incident pcurve");
    const NurbsCurve& pcurve = source.m_curves_2d[index].nurbs();
    const double t = pcurve.domain_start() +
        parameter * (pcurve.domain_end() - pcurve.domain_start());
    const NurbsSurface& surface = source.m_surfaces[source.m_faces[face].surface_index].nurbs();
    const Vector direction = normal(surface, pcurve.point_at(t));

    if (source.face_orientation(face) == Reversed)
        return -direction;

    return direction;
}

/// One where the edge at work is convex, minus one where it is concave.
int edge_type(const Context& context) {

    const std::vector<Use>& uses = context.uses[context.edge];
    const BRepEdge& edge = context.source.m_edges[context.edge];
    const NurbsCurve& curve = context.source.m_curves_3d[edge.curve_3d_index].nurbs();
    double sign = -1.0;

    if (shell_orientation(context, uses[0]) == Forward)
        sign = 1.0;

    int type = 0;

    for (int i = 1; i < 48; ++i) {
        const double t = i / 48.0;
        const double parameter = curve.domain_start() +
            t * (curve.domain_end() - curve.domain_start());
        const Vector tangent = unit(curve.evaluate(parameter, 1)[1]);
        const Vector first = source_normal(context, uses[0], t);
        const Vector second = source_normal(context, uses[1], t);
        const double turn = sign * tangent.dot(first.cross(second));
        require(
            std::abs(turn) > context.angular(),
            "Inward support graph requires consistently sharp source edges"
        );
        int current = -1;

        if (turn > 0.0)
            current = 1;

        require(
            type == 0 || current == type,
            "Inward source edge changes concavity within its parameter range"
        );
        type = current;
    }

    return type;
}

/// Require a curve and a parameter curve to agree at every parameter.
void certify(
    const NurbsCurve& world,
    const NurbsCurve& pcurve,
    const NurbsSurface& surface,
    double tolerance
) {

    const curve_surface_intersection::ParameterMatch match =
        curve_surface_intersection::same_parameter(
            world,
            pcurve,
            surface,
            tolerance
        );

    if (match != curve_surface_intersection::ParameterMatch::Matched)
        throw brep_assemble::ParameterError(
            "Inward section lacks certified paired parameters",
            world,
            pcurve,
            surface,
            tolerance,
            match
        );
}

/// Require a section to agree with its image on one of its two faces.
void certify_side(
    const Context& context,
    int section,
    int side,
    double tolerance
) {

    const Section& shared = context.sections[section];
    const NurbsSurface& surface = context.surface(context.uses[section][side].face);
    certify(
        shared.world,
        shared.pcurves[side],
        surface,
        tolerance
    );
}

/// Require the edge at work to agree with its images on both original faces.
void certify_source_edge(const Context& context) {

    const BRep& source = context.source;
    const BRepEdge& edge = source.m_edges[context.edge];
    const NurbsCurve& world = source.m_curves_3d[edge.curve_3d_index].nurbs();

    for (const Use& use : context.uses[context.edge]) {
        const int face = context.faces[use.face].source;
        const int index = source.pcurve_index(context.edge, face, use.orientation);
        require(index >= 0, "Inward source lacks an incident pcurve");
        const NurbsSurface& surface = source.m_surfaces[source.m_faces[face].surface_index].nurbs();
        certify(
            world,
            source.m_curves_2d[index].nurbs(),
            surface,
            context.tolerance * 0.125
        );
    }
}

/// Certify every original edge and list the concave ones.
std::vector<int> concave_edges(Context& context) {

    std::vector<int> result;

    for (int edge = 0; edge < context.source.edge_count(); ++edge) {
        if (context.uses[edge].empty())
            continue;

        context.edge = edge;
        certify_source_edge(context);

        if (edge_type(context) < 0)
            result.push_back(edge);
    }

    return result;
}

// ═══════════════════════════════════════════════════════════════════════════
// Context tube
// ═══════════════════════════════════════════════════════════════════════════

/// The half cylinder about a segment that starts along one normal and passes through another.
NurbsSurface half_cylinder(const std::array<Point, 2>& spine, const Vector& a, const Vector& b) {

    const std::array<Vector, 5> radial = {a, a + b, b, b - a, -a};
    const double w = std::sqrt(0.5);
    const std::array<double, 5> weights = {1, w, 1, w, 1};
    NurbsSurface surface(
        3,
        true,
        2,
        3,
        2,
        5
    );
    surface.m_nurbsknot[0] = {0, 1};
    surface.m_nurbsknot[1] = {0, 0, 0.5, 0.5, 1, 1};

    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 5; ++j) {
            const Point pole = spine[i] + radial[j];
            double* cv = surface.cv(i, j);
            cv[3] = weights[j];

            for (int d = 0; d < 3; ++d)
                cv[d] = pole[d] * cv[3];
        }

    require(surface.is_valid(), "Context tube generated invalid rational support");

    return surface;
}

/// The vertex at a point, added where there is none.
int vertex_at(BRep& brep, const Point& point, double tolerance) {

    for (int i = 0; i < brep.vertex_count(); ++i)
        if (brep.m_vertices[i].point.distance(point) <= tolerance)
            return i;

    return brep.add_vertex(point, tolerance);
}

/// The face over the unit square of a surface, its normal towards a point.
BRep unit_face(const NurbsSurface& surface, const Point& inside, double tolerance) {

    const std::array<NurbsCurve, 4> worlds = {
        surface.iso_curve(0, 0),
        surface.iso_curve(1, 1),
        surface.iso_curve(0, 1),
        surface.iso_curve(1, 0)
    };
    const std::array<Point, 4> first =
        {Point(0, 0, 0), Point(1, 0, 0), Point(0, 1, 0), Point(0, 0, 0)};
    const std::array<Point, 4> last =
        {Point(1, 0, 0), Point(1, 1, 0), Point(1, 1, 0), Point(0, 1, 0)};
    const std::array<BRepOrientation, 4> turns = {Forward, Forward, Reversed, Reversed};
    BRep result;
    result.add_surface(surface);
    std::vector<BRepRef> wire;

    for (int i = 0; i < 4; ++i) {
        const NurbsCurve pcurve = NurbsCurve::create(false, 1, {first[i], last[i]});
        certify(
            worlds[i],
            pcurve,
            surface,
            tolerance
        );
        const int a = vertex_at(result, worlds[i].point_at_start(), tolerance);
        const int b = vertex_at(result, worlds[i].point_at_end(), tolerance);
        const int edge = result.add_edge(
            result.add_curve_3d(worlds[i]),
            a,
            b,
            tolerance
        );
        result.add_pcurve(edge, 0, result.add_curve_2d(pcurve));
        wire.push_back({edge, turns[i]});
    }

    result.add_face(0, {{result.add_wire(wire), Forward}}, tolerance);
    const Point middle = surface.point_at(0.5, 0.5);
    BRepOrientation orientation = Forward;

    if (surface.normal_at(0.5, 0.5).dot(middle - inside) > 0)
        orientation = Reversed;

    result.add_shell({{0, orientation}});

    return result;
}

/// Require the original faces on both sides of the edge at work to be flat.
void require_flat_sources(const Context& context, const std::array<Use, 2>& uses) {

    for (const Use& use : uses) {
        const int face = context.faces[use.face].source;
        const NurbsSurface& surface =
            context.source.m_surfaces[context.source.m_faces[face].surface_index].nurbs();
        const bool is_flat = surface.is_planar(nullptr, context.tolerance * 0.125);
        require(is_flat, "Context tube requires original planar normal supports");
    }
}

/// The half cylinder about a straight edge that touches a displaced plane and ends on a fixed one.
OffsetFace context_tube(const Context& context, int retained, int stationary) {

    const BRepEdge& edge = context.source.m_edges[context.edge];
    const NurbsCurve& spine = context.source.m_curves_3d[edge.curve_3d_index].nurbs();
    const bool is_segment = spine.degree() == 1 && spine.cv_count() == 2 && !spine.is_rational();
    require(is_segment, "Context tube requires one polynomial straight source span");
    require(
        context.surface(retained).is_planar() && context.surface(stationary).is_planar(),
        "Context tube requires planar retained and stationary supports"
    );
    const std::array<Point, 2> ends = {spine.point_at_start(), spine.point_at_end()};
    const Vector axis = unit(ends[1] - ends[0]);
    const std::vector<Use>& uses = context.uses[context.edge];
    const Use retained_use = uses[context.side(context.edge, retained)];
    const Vector a = source_normal(context, retained_use, 0.5) * context.distance;
    const double radius = std::abs(context.distance);
    const Use stationary_use = uses[context.side(context.edge, stationary)];
    require_flat_sources(context, {retained_use, stationary_use});
    const Vector b = source_normal(context, stationary_use, 0.5) * -radius;
    const double tolerance = context.tolerance * 0.125;
    const bool is_square = std::abs(a.magnitude() - radius) <= tolerance &&
        std::abs(a.dot(axis)) <= tolerance && std::abs(b.dot(axis)) <= tolerance &&
        std::abs(unit(a).dot(unit(b))) <= 512 * Epsilon;
    require(is_square, "Context tube requires orthogonal equal-radius affine geometry");
    const Point middle = ends[0] + (ends[1] - ends[0]) * 0.5;
    BRep result = unit_face(half_cylinder(ends, a, b), middle, tolerance);
    require(result.is_valid(), "Context tube has invalid boundary geometry");

    return {std::move(result), -1, {}};
}

/// Inverse of the map from parameters to a parallelogram.
struct PlaneChart {
    Point origin; // Corner of the parallelogram.
    Vector u; // First side.
    Vector v; // Second side.
    double uu; // First side squared.
    double vv; // Second side squared.
    double uv; // Product of the sides.
    double determinant; // Area squared.
    std::pair<double, double> du; // First parameter range.
    std::pair<double, double> dv; // Second parameter range.

    /// Parameters of the foot of a point.
    Point project(const Point& point) const {

        const Vector delta = point - origin;
        const double a = (delta.dot(u) * vv - delta.dot(v) * uv) / determinant;
        const double b = (delta.dot(v) * uu - delta.dot(u) * uv) / determinant;

        return Point(
            du.first + a * (du.second - du.first),
            dv.first + b * (dv.second - dv.first),
            0
        );
    }

    /// The segment in parameters under a segment in space.
    NurbsCurve segment(const NurbsCurve& world) const {

        const Point first = project(world.point_at_start());
        const Point last = project(world.point_at_end());

        return NurbsCurve::create(false, 1, {first, last});
    }
};

/// The chart of a surface that is a parallelogram.
PlaneChart plane_chart(const NurbsSurface& plane, double tolerance) {

    const bool is_affine = !plane.is_rational() && plane.degree(0) == 1 && plane.degree(1) == 1 &&
        plane.cv_count(0) == 2 && plane.cv_count(1) == 2;
    require(is_affine, "Context tube requires an affine planar chart");
    const Point origin = plane.get_cv(0, 0);
    const Vector u = plane.get_cv(1, 0) - origin;
    const Vector v = plane.get_cv(0, 1) - origin;
    require(
        (plane.get_cv(1, 1) - origin - u - v).magnitude() <= tolerance,
        "Context tube plane has a nonaffine chart"
    );
    const double uu = u.dot(u);
    const double vv = v.dot(v);
    const double uv = u.dot(v);
    const double determinant = uu * vv - uv * uv;
    require(std::isfinite(determinant) && determinant > 0, "Context tube plane chart is singular");

    return {origin, u, v, uu, vv, uv, determinant, plane.domain(0), plane.domain(1)};
}

// ═══════════════════════════════════════════════════════════════════════════
// Concave edges
// ═══════════════════════════════════════════════════════════════════════════

/// A tube that replaces a concave edge by two sections.
struct TubeJoint {
    int edge; // Original edge, now the section with the first side.
    int second; // Section with the second side.
    int face; // The tube among the displaced faces.
    std::array<Use, 2> adjacent; // Uses of the edge by its two sides.
    bool is_context; // Whether the second side stays in place.
};

/// Whether the original of a displaced face stays in place.
bool is_stationary(const Context& context, int face, const std::vector<int>& stationary_faces) {
    return contains(stationary_faces, context.faces[face].source);
}

/// Append the tube of a concave edge and split the edge into its two sections.
TubeJoint append_tube(Context& context, int edge, const std::vector<int>& stationary_faces) {

    std::array<Use, 2> adjacent = {context.uses[edge][0], context.uses[edge][1]};
    const bool is_first = is_stationary(context, adjacent[0].face, stationary_faces);
    const bool is_second = is_stationary(context, adjacent[1].face, stationary_faces);
    require(!(is_first && is_second), "Context tube does not support adjacent stationary openings");

    if (is_first) {
        std::swap(adjacent[0], adjacent[1]);
        std::swap(context.uses[edge][0], context.uses[edge][1]);
    }

    const int tube = static_cast<int>(context.faces.size());
    const bool is_context = is_first || is_second;

    if (is_context)
        context.faces.push_back(context_tube(context, adjacent[0].face, adjacent[1].face));
    else
        context.faces.push_back(inward_tube(
            context.source,
            context.faces,
            edge,
            adjacent[0].face,
            adjacent[1].face,
            context.tolerance
        ));

    context.face_edges.push_back({});
    context.boundary_sections.push_back({});
    const int second = static_cast<int>(context.sections.size());
    context.sections.push_back({});
    context.uses.push_back({adjacent[1], {tube, Forward}});
    context.ends.push_back(context.ends[edge]);
    context.uses[edge] = {adjacent[0], {tube, Forward}};
    std::vector<int>& replaced = context.face_edges[adjacent[1].face];
    const auto old_border = std::find(replaced.begin(), replaced.end(), edge);
    require(old_border != replaced.end(), "Concave side lost its source boundary ancestry");
    *old_border = second;
    context.face_edges[tube] = {edge, second};

    return {edge, second, tube, adjacent, is_context};
}

/// Require the two faces of a section to touch along it, sampled over a range.
void require_tangent(
    const Context& context,
    int section,
    const std::pair<double, double>& range,
    std::string_view message
) {

    const Section& shared = context.sections[section];
    const NurbsSurface& first = context.surface(context.uses[section][0].face);
    const NurbsSurface& second = context.surface(context.uses[section][1].face);

    for (int sample = 0; sample <= 48; ++sample) {
        const double t = range.first + sample / 48.0 * (range.second - range.first);
        const Vector a = normal(first, shared.pcurves[0].point_at(t));
        const Vector b = normal(second, shared.pcurves[1].point_at(t));
        require(std::abs(a.dot(b)) > 1.0 - context.angular(), message);
    }
}

/// The parameter curve of a tube along one of its two long borders.
NurbsCurve tube_border(int side) {
    return NurbsCurve::create(false, 1, {{0, double(side), 0}, {1, double(side), 0}});
}

/// Set the section between a context tube and one of its sides from the border of the tube.
void context_side(Context& context, const TubeJoint& joint, int side) {

    const std::array<int, 2> sections = {joint.edge, joint.second};
    const int index = sections[side];
    const BRep& tube = context.faces[joint.face].brep;
    Section& section = context.sections[index];
    section.valid = true;
    section.tangent = side == 0;
    const int border = 2 * side;
    section.world = tube.m_curves_3d[tube.m_edges[border].curve_3d_index].nurbs();
    const NurbsSurface& plane = context.surface(joint.adjacent[side].face);
    const PlaneChart chart = plane_chart(plane, context.tolerance * 0.125);
    section.pcurves[0] = chart.segment(section.world);
    section.pcurves[1] = tube_border(side);

    for (NurbsCurve& pcurve : section.pcurves)
        require(
            pcurve.set_domain(section.world.domain_start(), section.world.domain_end()),
            "Context tube physical border parameter normalization failed"
        );

    for (int use = 0; use < 2; ++use)
        certify_side(
            context,
            index,
            use,
            context.tolerance * 0.125
        );

    if (side == 0)
        require_tangent(
            context,
            index,
            section.world.domain(),
            "Context tube does not meet its retained side tangentially"
        );

    context.boundary_sections[joint.face][border] = index;
}

/// Set the section between an inward tube and one of its sides from the border of the side.
void displaced_side(Context& context, const TubeJoint& joint, int side) {

    const std::array<int, 2> sections = {joint.edge, joint.second};
    const int index = sections[side];
    const Use& use = joint.adjacent[side];
    const BRep& displaced = context.faces[use.face].brep;
    const int local = context.faces[use.face].edges.at(joint.edge);
    Section& section = context.sections[index];
    section.valid = true;
    section.tangent = true;
    section.world = displaced.m_curves_3d[displaced.m_edges[local].curve_3d_index].nurbs();
    const int pcurve = displaced.pcurve_index(local, 0, use.orientation);
    require(pcurve >= 0, "Concave tube boundary lacks its displaced pcurve");
    section.pcurves[0] = displaced.m_curves_2d[pcurve].nurbs();
    section.pcurves[1] = tube_border(side);
    require(
        section.world.set_domain(0, 1) && section.pcurves[0].set_domain(0, 1),
        "Could not normalize concave tangent border"
    );

    for (int i = 0; i < 2; ++i)
        certify_side(
            context,
            index,
            i,
            context.tolerance * 0.25
        );

    require_tangent(
        context,
        index,
        {0.0, 1.0},
        "Concave tube does not meet its displaced side tangentially"
    );
    context.boundary_sections[use.face][local] = index;
    context.boundary_sections[joint.face][2 * side] = index;
}

/// The face that trims the end of a tube and the edges it shares with the tube's sides.
struct TubeCap {
    int face = -1; // Displaced face.
    std::array<int, 2> neighbors = {-1, -1}; // Edge shared with each side.
};

/// Find what trims a tube at a vertex.
TubeCap tube_cap(const Context& context, const TubeJoint& joint, int vertex) {

    TubeCap cap;

    for (int neighbor : context.vertices[vertex]) {
        if (neighbor == joint.edge)
            continue;

        for (const Use& use : context.uses[neighbor]) {
            if (use.face == joint.adjacent[0].face) {
                cap.neighbors[0] = neighbor;
            } else if (use.face == joint.adjacent[1].face) {
                cap.neighbors[1] = neighbor;
            } else {
                require(
                    cap.face < 0 || cap.face == use.face,
                    "Concave endpoint has ambiguous trimming support"
                );
                cap.face = use.face;
            }
        }
    }

    require(
        cap.face >= 0 && cap.neighbors[0] >= 0 && cap.neighbors[1] >= 0,
        "Concave endpoint requires two side/cap section ancestors"
    );

    return cap;
}

/// Require a displaced plane square to the spine at the end of a context tube.
void check_context_cap(
    const Context& context,
    int cap,
    const std::array<int, 2>& ends,
    const std::vector<int>& stationary_faces
) {

    const NurbsSurface& surface = context.surface(cap);
    require(
        !is_stationary(context, cap, stationary_faces) && surface.is_planar(),
        "Context tube requires retained planar end supports"
    );
    const std::vector<BRepVertex>& vertices = context.source.m_vertices;
    const Vector axis = unit(vertices[ends[1]].point - vertices[ends[0]].point);
    const Vector direction = normal(surface, {surface.domain(0).first, surface.domain(1).first, 0});
    require(
        std::abs(std::abs(axis.dot(direction)) - 1) <= 512 * Epsilon,
        "Context tube end supports must be perpendicular to spine"
    );
}

/// Split the vertex at one end of a tube in two, joined by the rim the tube leaves on its cap.
void split_tube_end(
    Context& context,
    const TubeJoint& joint,
    int end,
    const std::vector<int>& stationary_faces
) {

    const std::array<int, 2> ends = context.ends[joint.edge];
    const int vertex = ends[end];
    const TubeCap cap = tube_cap(context, joint, vertex);

    if (joint.is_context)
        check_context_cap(
            context,
            cap.face,
            ends,
            stationary_faces
        );

    const int split_vertex = static_cast<int>(context.points.size());
    context.points.push_back({});
    context.tangent_pairs.push_back({-1, -1});
    context.ends[joint.second][end] = split_vertex;
    std::array<int, 2>& neighbor_ends = context.ends[cap.neighbors[1]];
    const auto shared = std::find(neighbor_ends.begin(), neighbor_ends.end(), vertex);
    require(shared != neighbor_ends.end(), "Concave endpoint lost its side ancestry");
    *shared = split_vertex;
    const int rim = static_cast<int>(context.sections.size());
    context.sections.push_back({});
    context.uses.push_back({{cap.face, Forward}, {joint.face, Forward}});
    context.ends.push_back({vertex, split_vertex});
    context.face_edges[cap.face].push_back(rim);
    context.face_edges[joint.face].push_back(rim);
    context.tangent_pairs[vertex] = {cap.neighbors[0], rim};

    if (!joint.is_context)
        context.tangent_pairs[split_vertex] = {cap.neighbors[1], rim};
}

/// List the edges at every vertex of the expanded graph, three each.
void collect_vertices(Context& context) {

    context.vertices.assign(context.points.size(), {});

    for (int edge = 0; edge < static_cast<int>(context.sections.size()); ++edge) {
        if (context.uses[edge].empty())
            continue;

        for (int vertex : context.ends[edge])
            context.vertices[vertex].push_back(edge);
    }

    for (const std::vector<int>& edges : context.vertices)
        require(
            edges.empty() || edges.size() == 3,
            "Expanded inward graph has invalid vertex incidence"
        );
}

/// Replace every concave edge by a tube.
void expand_support_graph(Context& context, const std::vector<int>& stationary_faces) {

    const std::vector<int> concave = concave_edges(context);
    std::set<int> tube_vertices;

    for (int edge : concave) {
        context.stage = "concave tube support graph";
        context.edge = edge;
        const TubeJoint joint = append_tube(context, edge, stationary_faces);

        for (int side = 0; side < 2; ++side) {
            if (joint.is_context)
                context_side(context, joint, side);
            else
                displaced_side(context, joint, side);
        }

        for (int end = 0; end < 2; ++end) {
            context.vertex = context.ends[edge][end];
            const bool is_new = tube_vertices.insert(context.vertex).second;
            require(
                is_new,
                "Inward support graph does not yet resolve multiple concave tubes at one vertex"
            );
            split_tube_end(
                context,
                joint,
                end,
                stationary_faces
            );
        }
    }

    collect_vertices(context);
    context.edge = -1;
    context.vertex = -1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Sections
// ═══════════════════════════════════════════════════════════════════════════

/// The one curve where two displaced faces cross.
brep_section::FaceCurve adjacent_section(const Context& context, int first, int second) {

    const BRep& a = context.faces[first].brep;
    const BRep& b = context.faces[second].brep;
    const brep_section::FaceResult result = brep_section::faces(a, b, context.tolerance * 0.0625);

    try {
        require(result.complete, result.failure);
        require(
            result.overlaps.empty() && result.curves.size() == 1,
            "Inward adjacent faces require exactly one transverse section branch"
        );
    } catch (const std::exception& failure) {
        InwardError error = diagnostic(context, failure);
        error.first_support = a;
        error.second_support = b;
        error.section_result = result;
        throw error;
    }

    return result.curves[0];
}

/// Intersect the two faces of every edge whose section is not known.
void intersect_neighbors(Context& context) {

    context.stage = "adjacent displaced supports";

    for (int edge = 0; edge < static_cast<int>(context.sections.size()); ++edge) {
        if (context.uses[edge].empty() || context.sections[edge].valid)
            continue;

        context.edge = edge;
        const std::vector<Use>& uses = context.uses[edge];
        const brep_section::FaceCurve curve = adjacent_section(context, uses[0].face, uses[1].face);
        Section& section = context.sections[edge];
        section.valid = true;
        section.world = curve.world;
        section.pcurves = {curve.first_pcurve, curve.second_pcurve};
        require(section.world.set_domain(0, 1), "Could not normalize inward section range");

        for (int side = 0; side < 2; ++side) {
            require(
                section.pcurves[side].set_domain(0, 1),
                "Could not normalize inward pcurve range"
            );
            certify_side(
                context,
                edge,
                side,
                context.tolerance * 0.25
            );
        }
    }

    context.edge = -1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Triple vertices
// ═══════════════════════════════════════════════════════════════════════════

/// A parameter curve over the unit square instead of the domain of its surface.
NurbsCurve normalized_uv(const NurbsCurve& curve, const NurbsSurface& surface) {

    NurbsCurve result = curve;

    for (int i = 0; i < result.cv_count(); ++i)
        for (int direction = 0; direction < 2; ++direction) {
            const std::pair<double, double> domain = surface.domain(direction);
            const double shifted = curve.cv(i)[direction] - domain.first * curve.weight(i);
            result.cv(i)[direction] = shifted / (domain.second - domain.first);
        }

    return result;
}

/// A tolerance over the unit square of a surface.
double uv_tolerance(const NurbsSurface& surface, double tolerance) {

    Point low = surface.get_cv(0, 0);
    Point high = low;

    for (int i = 0; i < surface.cv_count(0); ++i)
        for (int j = 0; j < surface.cv_count(1); ++j) {
            const Point pole = surface.get_cv(i, j);

            for (int d = 0; d < 3; ++d) {
                low[d] = std::min(low[d], pole[d]);
                high[d] = std::max(high[d], pole[d]);
            }
        }

    const double diameter = low.distance(high);
    require(
        std::isfinite(diameter) && diameter > 0.0,
        "Inward support has a collapsed control hull"
    );
    const double result = tolerance * 0.0625 / diameter;
    require(result > 64.0 * Epsilon, "Inward crossings are below parameter resolution");

    return result;
}

/// The one face two sections share.
int common_face(const Context& context, int first, int second) {

    int result = -1;

    for (const Use& a : context.uses[first])
        for (const Use& b : context.uses[second])
            if (a.face == b.face) {
                require(result < 0, "Ambiguous inward vertex face incidence");
                result = a.face;
            }

    require(result >= 0, "Inward vertex sections do not share a face");

    return result;
}

/// Record a parameter at the end of a section that lies at the vertex at work.
void add_event(Context& context, int section, double parameter) {

    const std::array<int, 2>& ends = context.ends[section];
    const auto end = std::find(ends.begin(), ends.end(), context.vertex);
    require(end != ends.end(), "Inward crossing lost source vertex ancestry");
    context.sections[section].events[end - ends.begin()].push_back(parameter);
}

/// Cross two sections on the face they share.
void vertex_event(Context& context, int first, int second) {

    const int face = common_face(context, first, second);
    const NurbsSurface& surface = context.surface(face);
    const curve_intersection::Result result = curve_intersection::intersect(
        normalized_uv(context.pcurve(first, face), surface),
        normalized_uv(context.pcurve(second, face), surface),
        uv_tolerance(surface, context.tolerance)
    );
    require(result.complete, result.failure);
    require(
        result.overlaps.empty() && result.points.size() == 1 && !result.points[0].tangent,
        "Inward triple vertex requires one transverse pcurve crossing per incident face"
    );
    const curve_intersection::Hit& hit = result.points[0];
    add_event(context, first, hit.a);
    add_event(context, second, hit.b);
}

/// What the three sections at a vertex say about it.
struct VertexReadings {
    std::vector<Point> positions{}; // Positions on the sections and faces.
    std::map<int, Vector> normals{}; // Normal of each face.

    /// Mean of the positions.
    Point center() const {

        Vector shift;

        for (const Point& point : positions)
            shift += point - positions[0];

        return positions[0] + shift / static_cast<double>(positions.size());
    }
};

/// Settle the parameter of a section at the vertex at work and read positions and normals there.
void read_section(Context& context, int edge, VertexReadings& readings) {

    Section& section = context.sections[edge];
    int end = 1;

    if (context.ends[edge][0] == context.vertex)
        end = 0;

    const std::vector<double>& events = section.events[end];
    size_t expected = 2;

    if (context.tangent_pairs[context.vertex].first >= 0 && !section.tangent)
        expected = 1;

    require(
        events.size() == expected,
        "Inward vertex lacks its independent parameter observations"
    );
    double parameter = 0.0;

    for (double event : events)
        parameter += event / static_cast<double>(events.size());

    const Point point = section.world.point_at(parameter);

    for (double event : events)
        require(
            point.distance(section.world.point_at(event)) <= context.tolerance * 0.125,
            "Incident inward pcurve crossings disagree in world space"
        );

    section.cuts[end] = parameter;
    readings.positions.push_back(point);

    for (int side = 0; side < 2; ++side) {
        const int face = context.uses[edge][side].face;
        const NurbsSurface& surface = context.surface(face);
        const Point uv = section.pcurves[side].point_at(parameter);
        readings.positions.push_back(surface.point_at(uv[0], uv[1]));
        readings.normals[face] = normal(surface, uv);
    }
}

/// Require the faces at a tube's end to touch along its border and the third to cross them.
void check_tube_vertex(const Context& context, const std::map<int, Vector>& normals) {

    int border = -1;

    for (int edge : context.vertices[context.vertex])
        if (border < 0 && context.sections[edge].tangent)
            border = edge;

    require(border >= 0, "Split inward vertex has no tangent support border");
    const std::vector<Use>& uses = context.uses[border];
    const Vector first = normals.at(uses[0].face);
    const Vector second = normals.at(uses[1].face);
    require(
        std::abs(first.dot(second)) > 1.0 - context.angular(),
        "Tube and side supports are not tangent at their shared vertex"
    );
}

/// Settle the position of the vertex at work from its three sections.
void reconcile_vertex(Context& context) {

    VertexReadings readings;

    for (int edge : context.vertices[context.vertex])
        read_section(context, edge, readings);

    const Point center = readings.center();

    for (const Point& point : readings.positions)
        require(
            point.distance(center) <= context.tolerance * 0.25,
            "Inward sections do not define one shared triple vertex"
        );

    require(
        readings.normals.size() == 3,
        "Inward vertex must have three distinct incident supports"
    );
    auto it = readings.normals.begin();
    const Vector a = (it++)->second;
    const Vector b = (it++)->second;
    const Vector c = it->second;

    if (context.tangent_pairs[context.vertex].first < 0) {
        require(
            std::abs(a.dot(b.cross(c))) > 512.0 * Epsilon,
            "Inward triple supports are singular or tangent"
        );
    } else {
        check_tube_vertex(context, readings.normals);
        const double ab = a.cross(b).magnitude();
        const double ac = a.cross(c).magnitude();
        const double bc = b.cross(c).magnitude();
        const double widest = std::max({ab, ac, bc});
        require(widest > 512.0 * Epsilon, "Tube endpoint trimming support is tangent to the tube");
    }

    context.points[context.vertex] = center;
}

/// Cross the sections at every vertex, those that touch there excepted, and settle its position.
void synchronize_vertices(Context& context) {

    context.stage = "triple vertex pcurve intersections";

    for (int vertex = 0; vertex < static_cast<int>(context.vertices.size()); ++vertex) {
        const std::vector<int>& edges = context.vertices[vertex];

        if (edges.empty())
            continue;

        context.vertex = vertex;
        const std::pair<int, int>& touching = context.tangent_pairs[vertex];

        for (int i = 0; i < 3; ++i)
            for (int j = i + 1; j < 3; ++j)
                if (std::minmax(edges[i], edges[j]) != std::minmax(touching.first, touching.second))
                    vertex_event(context, edges[i], edges[j]);
    }

    context.stage = "shared triple vertex reconciliation";

    for (int vertex = 0; vertex < static_cast<int>(context.vertices.size()); ++vertex)
        if (!context.vertices[vertex].empty()) {
            context.vertex = vertex;
            reconcile_vertex(context);
        }

    context.vertex = -1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Trimming
// ═══════════════════════════════════════════════════════════════════════════

/// The part of a curve between two parameters over the unit range, reversed where they fall.
NurbsCurve trimmed(const NurbsCurve& curve, const std::array<double, 2>& ends) {

    NurbsCurve result = curve;
    require(
        std::abs(ends[1] - ends[0]) > 128.0 * Epsilon,
        "Inward section collapses between triple vertices"
    );
    require(
        result.trim(std::min(ends[0], ends[1]), std::max(ends[0], ends[1])),
        "Could not trim inward section"
    );

    if (ends[1] < ends[0])
        require(result.reverse(), "Could not orient inward section from source edge ancestry");

    require(result.set_domain(0, 1), "Could not synchronize trimmed inward section parameters");

    return result;
}

/// Whether a curve starts and ends within tolerance of two points.
bool ends_at(
    const NurbsCurve& curve,
    const Point& first,
    const Point& last,
    double tolerance
) {
    return curve.point_at_start().distance(first) <= tolerance &&
        curve.point_at_end().distance(last) <= tolerance;
}

/// Trim every section between its two vertices.
void trim_sections(Context& context) {

    context.stage = "synchronized section trimming";

    for (int edge = 0; edge < static_cast<int>(context.sections.size()); ++edge) {
        Section& section = context.sections[edge];

        if (!section.valid)
            continue;

        context.edge = edge;
        section.world = trimmed(section.world, section.cuts);

        for (int side = 0; side < 2; ++side) {
            section.pcurves[side] = trimmed(section.pcurves[side], section.cuts);
            certify_side(
                context,
                edge,
                side,
                context.tolerance * 0.25
            );
        }

        const Point& first = context.points[context.ends[edge][0]];
        const Point& last = context.points[context.ends[edge][1]];
        const bool is_kept = ends_at(
            section.world,
            first,
            last,
            context.tolerance * 0.25
        );
        require(is_kept, "Trimmed inward section lost its shared triple vertices");
    }

    context.edge = -1;
}

// ═══════════════════════════════════════════════════════════════════════════
// Context borders
// ═══════════════════════════════════════════════════════════════════════════

/// Whether a parameter curve is one polynomial segment.
bool is_plain_segment(const NurbsCurve& curve) {
    return !curve.is_rational() && curve.dimension() >= 2 && curve.degree() == 1 &&
        curve.cv_count() == 2;
}

/// Parameter direction a segment runs along, -1 where it is oblique.
int varying_direction(const Point& a, const Point& b) {

    if (a[0] == b[0])
        return 1;

    if (a[1] == b[1])
        return 0;

    return -1;
}

/// The exact parameter of a segment at a distance from its start, false where rounding enters.
bool exact_parameter(
    double delta,
    double width,
    double start,
    double span,
    double& parameter
) {

    const double fraction = delta / width;

    if (!std::isfinite(fraction) || fraction < 0 || fraction > 1 ||
        !nurbs_coincidence::exact_products_equal(
            fraction,
            width,
            delta,
            1
        ))
        return false;

    const double shift = fraction * span;

    if (!nurbs_coincidence::exact_products_equal(
        fraction,
        span,
        shift,
        1
    ))
        return false;

    parameter = start + shift;
    double recovered = 0;

    return std::isfinite(parameter) &&
        nurbs_coincidence::exact_difference(parameter, start, recovered) && recovered == shift;
}

/// The exact parameters of a border under the ends of a section that lies along it.
bool border_range(
    const NurbsCurve& border,
    const NurbsCurve& section,
    std::array<double, 2>& parameters
) {

    if (!is_plain_segment(border) || !is_plain_segment(section))
        return false;

    const Point a = border.get_cv(0);
    const Point b = border.get_cv(1);
    const std::array<Point, 2> marks = {section.get_cv(0), section.get_cv(1)};
    const int varying = varying_direction(a, b);

    if (varying < 0 || a[varying] == b[varying])
        return false;

    const int fixed = 1 - varying;

    if (a[fixed] != marks[0][fixed] || a[fixed] != marks[1][fixed])
        return false;

    const double start = border.domain_start();
    double width = 0;
    double span = 0;

    if (!nurbs_coincidence::exact_difference(b[varying], a[varying], width) ||
        !nurbs_coincidence::exact_difference(border.domain_end(), start, span) || !(span > 0))
        return false;

    std::array<double, 2> range{};

    for (int end = 0; end < 2; ++end) {
        double delta = 0;

        if (!nurbs_coincidence::exact_difference(marks[end][varying], a[varying], delta))
            return false;

        if (!exact_parameter(
            delta,
            width,
            start,
            span,
            range[end]
        ))
            return false;
    }

    if (range[0] == range[1])
        return false;

    parameters = range;

    return true;
}

/// Note that a section lies on the border of a face its original edge became.
void register_context_border(Context& context, int edge, int face) {

    const OffsetFace& displaced = context.faces[face];
    const auto found = displaced.edges.find(edge);
    require(found != displaced.edges.end(), "Context border lost original source-edge ancestry");
    const BRep& support = displaced.brep;
    const int local = found->second;
    const int index = support.pcurve_index(local, 0, Forward);
    require(index >= 0, "Context border lacks its original pcurve");
    const NurbsCurve& pcurve = support.m_curves_2d[index].nurbs();
    const int curve = support.m_edges[local].curve_3d_index;
    require(
        curve >= 0 && pcurve.domain() == support.m_curves_3d[curve].nurbs().domain(),
        "Context boundary requires identical raw world and pcurve parameter domains"
    );
    std::array<double, 2> range{};

    if (!border_range(pcurve, context.pcurve(edge, face), range))
        return;

    const bool is_section_new = context.boundary_sections[face].emplace(local, edge).second;
    require(is_section_new, "Context border has competing section identities");
    const bool is_range_new = context.border_ranges.emplace(std::make_pair(face, local), range)
        .second;
    require(is_range_new, "Context border has competing parameter correspondences");
}

/// Find the sections with fixed faces that lie on a border of the displaced face beside them.
void register_context_borders(Context& context, const std::vector<int>& stationary_faces) {

    for (int edge = 0; edge < context.source.edge_count(); ++edge) {
        if (!context.sections[edge].valid || context.sections[edge].tangent)
            continue;

        for (const Use& use : context.uses[edge]) {
            const int other = context.uses[edge][1 - context.side(edge, use.face)].face;

            if (is_stationary(context, other, stationary_faces) &&
                !is_stationary(context, use.face, stationary_faces))
                register_context_border(context, edge, use.face);
        }
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// Face arrangements
// ═══════════════════════════════════════════════════════════════════════════

/// Whether ranges cover the unit range end to end, up to gaps too small to bound material.
bool covers_section(std::vector<std::pair<double, double>>& pieces) {

    std::sort(pieces.begin(), pieces.end());
    double end = 0.0;

    for (const std::pair<double, double>& piece : pieces) {
        if (std::abs(piece.first - end) > SectionGap)
            return false;

        end = piece.second;
    }

    return !(std::abs(end - 1.0) > SectionGap);
}

/// Whether a wire is made of the expected sections, each whole.
bool complete_sections(
    const split::FaceSplit& result,
    const BRepRef& wire,
    const std::map<int, const split::EdgePiece*>& ancestry,
    const std::vector<int>& expected
) {

    std::map<int, std::vector<std::pair<double, double>>> intervals;
    std::set<int> edges;

    for (const BRepRef& edge : result.brep.wire_edges(wire)) {
        const auto found = ancestry.find(edge.index);

        if (found == ancestry.end() || found->second->section < 0 ||
            !edges.insert(edge.index).second)
            return false;

        const split::EdgePiece& piece = *found->second;
        const double first = std::min(piece.first, piece.last);
        const double last = std::max(piece.first, piece.last);

        if (!std::isfinite(first) || !std::isfinite(last) || first >= last)
            return false;

        intervals[piece.section].push_back({first, last});
    }

    if (intervals.size() != expected.size())
        return false;

    for (int section : expected) {
        const auto found = intervals.find(section);

        if (found == intervals.end() || !covers_section(found->second))
            return false;
    }

    return true;
}

/// The one region of a split face bounded by the expected sections alone.
int retained_face(const split::FaceSplit& result, const std::vector<int>& expected) {

    std::map<int, const split::EdgePiece*> ancestry;

    for (const split::EdgePiece& piece : result.edges)
        ancestry[piece.edge] = &piece;

    int selected = -1;

    for (int face : result.faces) {
        const BRepFace& candidate = result.brep.m_faces[face];

        if (candidate.wires.size() != 1)
            continue;

        if (!complete_sections(
            result,
            candidate.wires[0],
            ancestry,
            expected
        ))
            continue;

        require(selected < 0, "Inward arrangement has multiple retained section-only regions");
        selected = face;
    }

    require(
        selected >= 0,
        "Inward arrangement has no single section-only region with the original edge ancestry"
    );

    return selected;
}

/// A piece of a border that lies along a section.
struct BorderPiece {
    const Context& context; // Join.
    int face; // Displaced face.
    int border; // Its border.
    const Section& section; // Section along it.

    /// Parameter of the section at a parameter of the border.
    double parameter(double t) const {

        const auto image = context.border_ranges.find({face, border});

        if (image != context.border_ranges.end()) {
            const std::array<double, 2>& ends = image->second;

            return (t - ends[0]) / (ends[1] - ends[0]);
        }

        const BRep& brep = context.faces[face].brep;
        const NurbsCurve& boundary = brep.m_curves_3d[brep.m_edges[border].curve_3d_index].nurbs();
        const double span = boundary.domain_end() - boundary.domain_start();
        const double normalized = (t - boundary.domain_start()) / span;

        return (normalized - section.cuts[0]) / (section.cuts[1] - section.cuts[0]);
    }

    /// A parameter of the section, set to its end where a point lies there.
    double snapped(double value, const Point& point) const {

        if (point.distance(section.world.point_at_start()) <= context.tolerance * 0.125)
            return 0.0;

        if (point.distance(section.world.point_at_end()) <= context.tolerance * 0.125)
            return 1.0;

        return value;
    }
};

/// Require a curve to agree with every parameter curve of an edge.
void certify_edge(
    const BRep& brep,
    const BRepEdge& edge,
    const NurbsCurve& curve,
    double tolerance
) {

    for (const BRepCurveOnSurface& relation : edge.pcurves)
        for (int index : {relation.curve_2d_index, relation.curve_2d_index_2}) {
            if (index < 0)
                continue;

            const NurbsSurface& surface = brep.m_surfaces[relation.surface_index].nurbs();
            certify(
                curve,
                brep.m_curves_2d[index].nurbs(),
                surface,
                tolerance
            );
        }
}

/// Give a piece of a border the curve and identity of the section along it.
void reconcile_piece(
    const Context& context,
    int face,
    int section_index,
    BRep& partition,
    split::EdgePiece& piece
) {

    const Section& section = context.sections[section_index];
    const BorderPiece border{context, face, piece.source_edge, section};
    double first = border.parameter(piece.first);
    double last = border.parameter(piece.last);

    if ((first + last) * 0.5 < 0.0 || (first + last) * 0.5 > 1.0)
        return;

    const BRepEdge& edge = partition.m_edges[piece.edge];
    const NurbsCurve& world = partition.m_curves_3d[edge.curve_3d_index].nurbs();
    first = border.snapped(first, world.point_at_start());
    last = border.snapped(last, world.point_at_end());
    require(
        std::min(first, last) >= 0.0 && std::max(first, last) <= 1.0 && first != last,
        "Coincident boundary extends beyond its synchronized tangent section"
    );
    NurbsCurve shared = trimmed(section.world, {first, last});
    require(
        shared.set_domain(world.domain_start(), world.domain_end()),
        "Could not synchronize a retained tangent boundary image"
    );
    require(
        partition.pcurve_index(piece.edge, 0, Forward) >= 0,
        "Retained tangent border lacks a pcurve"
    );
    require(
        shared.domain() == world.domain(),
        "Retained tangent border changed its parameter range"
    );
    const Point& start = partition.m_vertices[edge.start_vertex].point;
    const Point& end = partition.m_vertices[edge.end_vertex].point;
    const bool is_kept = ends_at(
        shared,
        start,
        end,
        context.tolerance * 0.25
    );
    require(is_kept, "Retained tangent border lost its oriented endpoint vertices");
    certify_edge(
        partition,
        edge,
        shared,
        context.tolerance * 0.25
    );
    partition.m_edges[piece.edge].curve_3d_index = partition.add_curve_3d(shared);
    piece.section = section_index;
    piece.first = first;
    piece.last = last;
}

/// Give every border of a split face that lies along a section the identity of that section.
void reconcile_boundaries(const Context& context, int face, split::FaceSplit& partition) {

    const std::map<int, int>& borders = context.boundary_sections[face];

    for (split::EdgePiece& piece : partition.edges) {
        const auto found = borders.find(piece.source_edge);

        if (piece.section < 0 && found != borders.end())
            reconcile_piece(
                context,
                face,
                found->second,
                partition.brep,
                piece
            );
    }
}

/// The displaced faces split by their sections, with the region kept of each.
struct Arrangement {
    std::vector<split::FaceSplit> partitions; // Split faces.
    std::vector<int> retained; // Region kept of each.
};

/// Split the face at work by its sections and choose the region to keep.
void arrange_face(const Context& context, Arrangement& arrangement) {

    const int face = context.active_face;
    const BRep& brep = context.faces[face].brep;
    std::vector<split::FaceCut> cuts;

    for (int edge : context.face_edges[face])
        if (needs_arrangement_cut(context, face, edge))
            cuts.push_back({context.sections[edge].world, context.pcurve(edge, face), edge});

    arrangement.partitions.push_back(
        split::split_brep_face_by_pcurves(
            brep,
            0,
            cuts,
            context.tolerance * 0.5
        )
    );
    split::FaceSplit& partition = arrangement.partitions.back();

    try {
        reconcile_boundaries(context, face, partition);
        arrangement.retained.push_back(retained_face(partition, context.face_edges[face]));
    } catch (const std::exception& failure) {
        InwardError error = diagnostic(context, failure);
        error.partition = partition.brep;
        error.candidate_faces = partition.faces;
        error.pieces = partition.edges;
        throw error;
    }
}

/// Sew the regions kept into one closed solid.
BRep assemble_faces(const Context& context, const Arrangement& arrangement) {

    const std::vector<split::FaceSplit>& partitions = arrangement.partitions;
    std::vector<brep_assemble::FaceUse> selected;

    for (size_t i = 0; i < partitions.size(); ++i) {
        const split::FaceSplit& part = partitions[i];
        selected.push_back({&part.brep, arrangement.retained[i], false, &part.edges, -1});
    }

    try {
        BRep result = brep_assemble::assemble(selected, context.tolerance);
        const bool is_one_solid = result.is_valid() && result.is_solid() &&
            result.solid_count() == 1 && result.shell_count() == 1;
        require(is_one_solid, "Inward joins did not reconstruct one closed oriented solid");
        require(
            result.face_count() == static_cast<int>(context.faces.size()),
            "Inward face ancestry changed unexpectedly"
        );

        return result;
    } catch (const brep_assemble::ParameterError&) {
        throw;
    } catch (const std::exception& failure) {
        InwardError error = diagnostic(context, failure);
        error.assembly_parts = partitions;
        error.assembly_faces = arrangement.retained;
        throw error;
    }
}

/// Split every displaced face by its sections and sew what is kept.
BRep rebuild_faces(Context& context) {

    context.stage = "face arrangements";
    Arrangement arrangement;

    for (int face = 0; face < static_cast<int>(context.faces.size()); ++face) {
        context.active_face = face;
        arrange_face(context, arrangement);
    }

    context.active_face = -1;
    context.stage = "closed shell assembly";

    return assemble_faces(context, arrangement);
}

}

// ═══════════════════════════════════════════════════════════════════════════
// Entry points
// ═══════════════════════════════════════════════════════════════════════════

InwardResult inward_with_ancestry(
    const BRep& source,
    std::vector<OffsetFace> faces,
    double distance,
    double tolerance,
    const std::vector<int>& stationary_faces
) {

    if (!std::isfinite(distance) || distance >= 0.0 || !std::isfinite(tolerance) ||
        tolerance <= 0.0)
        throw std::invalid_argument(
            "Inward joins require a finite negative distance and positive tolerance"
        );

    Context context{source, faces, distance, tolerance};

    try {
        collect_topology(context);
        validate_incidence(context);
        expand_support_graph(context, stationary_faces);
        intersect_neighbors(context);
        synchronize_vertices(context);
        trim_sections(context);
        register_context_borders(context, stationary_faces);
        InwardResult result{rebuild_faces(context), {}};

        for (const OffsetFace& face : context.faces)
            result.source_faces.push_back(face.source);

        return result;
    } catch (const InwardError&) {
        throw;
    } catch (const brep_assemble::ParameterError&) {
        throw;
    } catch (const std::exception& error) {
        throw diagnostic(context, error);
    }
}

BRep inward(
    const BRep& source,
    std::vector<OffsetFace> faces,
    double distance,
    double tolerance
) {

    InwardResult result = inward_with_ancestry(
        source,
        std::move(faces),
        distance,
        tolerance,
        {}
    );

    return std::move(result.brep);
}

}
