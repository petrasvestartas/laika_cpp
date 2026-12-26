#pragma once

#include "color.h"
#include "curve.h"
#include "guid.h"
#include "json.h"
#include "mesh.h"
#include "nurbscurve.h"
#include "nurbssurface.h"
#include "plane.h"
#include "point.h"
#include "polyline.h"
#include "surface.h"
#include "xform.h"
#include <array>
#include <functional>
#include <map>
#include <ranges>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace laika_proto {
class BRep;
}

namespace laika_cpp {

/// Functor projecting a pooled `Surface`, `Curve`, or `Curve2d` to its NURBS representation.
template <typename T>
struct NurbsProjector {

    /// Returns `item.nurbs()` by const reference.
    decltype(std::declval<const T&>().nurbs()) operator()(const T& item) const {
        return item.nurbs();
    }
};

/// Projects `pool` lazily to a view of each element's NURBS representation.
template <typename T>
std::ranges::transform_view<std::ranges::ref_view<const std::vector<T>>, NurbsProjector<T>>
nurbs(const std::vector<T>& pool) {
    return std::ranges::transform_view<
        std::ranges::ref_view<const std::vector<T>>,
        NurbsProjector<T>>(std::ranges::ref_view<const std::vector<T>>(pool), NurbsProjector<T>{});
}

/// RAII handle editing a pooled `Surface` or `Curve` as a mutable NURBS copy stored back on exit.
template <typename T>
struct NurbsEdit {
    T& item;                                                          // Referenced pool entry
    std::remove_cvref_t<decltype(item.nurbs())> value = item.nurbs(); // Editable NURBS copy

    /// Writes the edited NURBS value back into `item`.
    ~NurbsEdit() {
        item = T(value);
    }

    /// Provides pointer access to the editable NURBS copy.
    std::remove_cvref_t<decltype(std::declval<T&>().nurbs())>* operator->() {
        return &value;
    }

    /// Provides reference access to the editable NURBS copy.
    std::remove_cvref_t<decltype(std::declval<T&>().nurbs())>& operator*() {
        return value;
    }
};

/// Opens a mutable NURBS edit handle for `item`.
template <typename T>
NurbsEdit<T> edit(T& item) {
    return {item};
}

class BRep;

/// Returns the 2D pcurve of `c` lying on `plane` in the plane's UV coordinates.
Curve2d plane_pcurve(const Surface& plane, const Curve& c);

/// Computes the UV pcurve of `world` on `surface` near `guess` and stores maximum `deviation`.
Curve2d true_pcurve(
    const Surface& surface,
    const Curve& world,
    const std::function<Point(double)>& guess,
    double& deviation
);

/// Topological orientation carried by a parent-to-child reference.
enum class BRepOrientation {
    Forward = 0,  // Same direction as the underlying shape
    Reversed = 1, // Opposite direction to the underlying shape
    Internal = 2, // Embedded inside the parent with both sides inside
    External = 3, // Outside the parent with neither side inside
};

/// Reverses `Forward` and `Reversed` while leaving `Internal` and `External` unchanged.
BRepOrientation brep_reverse(BRepOrientation o);

/// Composes child orientation `b` through parent orientation `a`.
BRepOrientation brep_compose(BRepOrientation a, BRepOrientation b);

/// Oriented index reference into an owning topology table.
struct BRepRef {
    int index = -1;                                         // Index into the owning table
    BRepOrientation orientation = BRepOrientation::Forward; // Orientation of this use

    /// Compares table index and orientation for equality.
    bool operator==(const BRepRef& o) const {
        return index == o.index && orientation == o.orientation;
    }
};

/// Topological vertex with 3D position, tolerance, and optional identity metadata.
struct BRepVertex {
    Point point;                 // 3D vertex position
    double tolerance = 0.0;      // Vertex coincidence tolerance
    std::string guid;            // Optional persistent identifier
    std::string attributes_json; // Optional user attributes JSON object
};

/// Pcurve binding of an edge onto a surface, with an optional second slot for periodic seams.
struct BRepCurveOnSurface {
    int surface_index = -1;                     // Target surface index
    int curve_2d_index = -1;                    // Forward-use pcurve index
    int curve_2d_index_2 = -1;                  // Reversed-use seam pcurve index, or -1
    std::array<double, 2> range = {0.0, 0.0};   // Active parameter sub-range of forward pcurve
    std::array<double, 2> range_2 = {0.0, 0.0}; // Active parameter sub-range of reversed pcurve

    /// Returns true when orientation `o` selects the second seam pcurve slot.
    bool use_second(BRepOrientation o) const {
        return o == BRepOrientation::Reversed && curve_2d_index_2 >= 0;
    }

    /// Returns the pcurve pool index for edge use orientation `o`.
    int index_for(BRepOrientation o) const {
        if (use_second(o))
            return curve_2d_index_2;
        return curve_2d_index;
    }

    /// Returns a mutable reference to the pcurve slot for orientation `o`.
    int& slot_for(BRepOrientation o) {
        if (use_second(o))
            return curve_2d_index_2;
        return curve_2d_index;
    }
};

/// Topological edge referencing a 3D curve (or `-1` when degenerated), end vertices, and pcurves.
struct BRepEdge {
    int curve_3d_index = -1;                  // 3D curve index, or -1 when degenerated
    int start_vertex = -1;                    // Start vertex index
    int end_vertex = -1;                      // End vertex index
    double tolerance = 0.0;                   // Edge deviation tolerance
    bool degenerated = false;                 // True for pole or apex degenerated edges
    std::vector<BRepCurveOnSurface> pcurves;  // Surface pcurve bindings
    std::array<double, 2> range = {0.0, 0.0}; // Active 3D curve parameter sub-range
    std::string guid;                         // Optional persistent identifier
    std::string attributes_json;              // Optional user attributes JSON object
};

/// Closed or open topological loop of oriented edge uses.
struct BRepWire {
    std::vector<BRepRef> edges; // Oriented edge uses in wire traversal order
};

/// Trimmed topological face on a surface bounded by an outer wire and optional hole wires.
struct BRepFace {
    int surface_index = -1;                 // Underlying surface pool index
    std::vector<BRepRef> wires;             // Outer boundary wire followed by inner hole wires
    double tolerance = 0.0;                 // Face tolerance
    Color facecolor{0, 0, 0, 0};            // Per-face display color (alpha 0 means unset)
    std::string guid;                       // Optional persistent identifier
    std::string attributes_json;            // Optional user attributes JSON object
};

/// Connected or multi-face topological shell of oriented face uses.
struct BRepShell {
    std::vector<BRepRef> faces; // Oriented face uses
};

/// Solid region bounded by an outer shell and optional internal cavity shells.
struct BRepSolid {
    std::vector<BRepRef> shells; // Outer shell first, followed by cavity shells
};

/// Error that names the faces without triangles and keeps the meshes of the others.
struct FaceMeshError : std::runtime_error {
    std::vector<Mesh> meshes; // One mesh per face, empty where the face has none
    std::vector<int> faces;   // Faces without triangles

    /// Builds the message from the reason of every face without triangles.
    FaceMeshError(std::vector<Mesh> drawn, const std::map<int, std::string>& reasons);
};

/// Boundary-representation shape storing geometry pools and indexed topological tables.
class BRep {
private:
    mutable std::string _guid;             // Lazily minted persistent identifier
    mutable Mesh _mesh;                                // Cached welded display mesh
    mutable std::vector<double> _mesh_key;             // Geometry fingerprint of the cached mesh
    mutable std::vector<Mesh> _face_meshes;            // Cached default-quality face meshes
    mutable std::vector<double> _face_meshes_key;      // Geometry fingerprint of cached face meshes

public:
    std::string name = "my_brep";               // Shape display name
    bool is_visible = true;                     // Viewer visibility flag
    bool is_locked = false;                      // Viewer selection lock flag
    double width = 1.0;                         // Wireframe display line width
    Color surfacecolor = Color::lightgrey();    // Default face display color
    std::string units;                          // Coordinate length unit name (empty when unset)
    std::vector<Surface> m_surfaces;            // 3D surface geometry pool
    std::vector<Curve> m_curves_3d;             // 3D edge curve geometry pool
    std::vector<Curve2d> m_curves_2d;           // 2D surface-parameter pcurve pool
    std::vector<BRepVertex> m_vertices;         // Vertex topology table
    std::vector<BRepEdge> m_edges;              // Edge topology table
    std::vector<BRepWire> m_wires;              // Wire topology table
    std::vector<BRepFace> m_faces;              // Face topology table
    std::vector<BRepShell> m_shells;            // Shell topology table
    std::vector<BRepSolid> m_solids;            // Solid topology table

    // ═══════════════════════════════════════════════════════════════════════════
    // Constructors
    // ═══════════════════════════════════════════════════════════════════════════

    /// Constructs an empty BRep.
    BRep();

    /// Copies geometry and topology tables while clearing the lazy GUID.
    BRep(const BRep& other);

    /// Copy-assigns geometry and topology tables while clearing the lazy GUID.
    BRep& operator=(const BRep& other);

    /// Destroys the BRep.
    ~BRep();

    // ═══════════════════════════════════════════════════════════════════════════
    // Static constructors
    // ═══════════════════════════════════════════════════════════════════════════

    /// Creates an origin-centered axis-aligned box solid with side lengths `(sx, sy, sz)`.
    static BRep create_box(double sx, double sy, double sz);

    /// Creates a solid cylinder of `radius` and `height` along `+Z` from the origin.
    static BRep create_cylinder(double radius, double height);

    /// Creates an origin-centered solid sphere of `radius`.
    static BRep create_sphere(double radius);

    /// Creates a solid circular cone of base `radius` at `z = 0` and apex at `z = height`.
    static BRep create_cone(double radius, double height);

    /// Creates a solid truncated cone along `+Z` from `radius_base` to `radius_top`.
    static BRep create_frustum(double radius_base, double radius_top, double height);

    /// Creates a square-base pyramid solid of side `base` in `z = 0` and `height` along `+Z`.
    static BRep create_pyramid(double base, double height);

    /// Creates an origin-centered torus solid in the XY plane.
    static BRep create_torus(double major_radius, double minor_radius);

    /// Creates an origin-centered box `(sx, sy, sz)` with a cylindrical Z through-hole.
    static BRep create_block_with_hole(
        double sx,
        double sy,
        double sz,
        double hole_radius
    );

    /// Builds planar faces from closed `polylines` and optional `holes`, closing watertight shells.
    static BRep from_polylines(
        const std::vector<Polyline>& polylines,
        const std::vector<std::vector<Polyline>>& holes = {}
    );

    /// Builds planar faces from closed `curves` and optional `holes`, closing watertight shells.
    static BRep from_nurbscurves(
        const std::vector<NurbsCurve>& curves,
        const std::vector<std::vector<NurbsCurve>>& holes = {}
    );

    // ═══════════════════════════════════════════════════════════════════════════
    // Operators
    // ═══════════════════════════════════════════════════════════════════════════

    /// Compares metadata and geometry/topology table counts, ignoring GUID.
    bool operator==(const BRep& other) const;

    /// Returns the negation of `operator==`.
    bool operator!=(const BRep& other) const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Accessors
    // ═══════════════════════════════════════════════════════════════════════════

    /// Returns true when the lazy GUID has already been generated.
    bool has_guid() const {
        return !_guid.empty();
    }

    /// Returns the persistent GUID, generating one lazily on first access.
    const std::string& guid() const {
        if (_guid.empty())
            _guid = ::guid();
        return _guid;
    }

    /// Returns a mutable reference to the GUID, generating one lazily on first access.
    std::string& guid() {
        if (_guid.empty())
            _guid = ::guid();
        return _guid;
    }

    /// Clears the cached GUID so a fresh identifier is minted on next read.
    void refresh_guid() {
        _guid.clear();
    }

    /// Returns the number of vertices.
    int vertex_count() const;

    /// Returns the number of edges.
    int edge_count() const;

    /// Returns the number of wires.
    int wire_count() const;

    /// Returns the number of faces.
    int face_count() const;

    /// Returns the number of shells.
    int shell_count() const;

    /// Returns the number of solids.
    int solid_count() const;

    /// Returns true when `m_faces` is non-empty and `brep_check::check` finds no fatal errors.
    bool is_valid() const;

    /// Returns true when every non-degenerated edge of `shell_index` has even multiplicity.
    bool is_closed(int shell_index) const;

    /// Returns true when the BRep has at least one structurally valid closed orientable solid.
    bool is_solid() const;

    /// Returns the composed orientation of `face_index` in its owning solid or shell.
    BRepOrientation face_orientation(int face_index) const;

    /// Finds the pcurve binding of `edge_index` on `surface_index`, or `nullptr` when absent.
    const BRepCurveOnSurface* find_pcurve(int edge_index, int surface_index) const;

    /// Finds a mutable pcurve binding of `edge_index` on `surface_index`, or `nullptr` when absent.
    BRepCurveOnSurface* find_pcurve(int edge_index, int surface_index);

    /// Returns the 2D curve pool index of `edge_index` on `face_index` for `orientation`, or `-1`.
    int pcurve_index(int edge_index, int face_index, BRepOrientation orientation) const;

    /// Returns the oriented edge uses of `wire` composed with the wire's own orientation.
    std::vector<BRepRef> wire_edges(const BRepRef& wire) const;

    /// Returns all faces incident to `edge_index` with their composed edge-use orientations.
    std::vector<BRepRef> edge_faces(int edge_index) const;

    /// Returns all vertex 3D positions in vertex table order.
    std::vector<Point> vertex_points() const;

    /// Returns one outer-wire closed polyline per planar face, index-aligned with `face_planes()`.
    std::vector<Polyline> face_polylines() const;

    /// Returns outward-oriented planes for all planar faces emitted by `face_polylines()`.
    std::vector<Plane> face_planes() const;

    /// Returns the active 3D curve parameter interval of `edge_index`.
    std::pair<double, double> edge_range(int edge_index) const;

    /// Returns the active 2D parameter interval of pcurve binding `use`.
    std::pair<double, double> pcurve_range(
        const BRepCurveOnSurface& use,
        bool second = false
    ) const;

    /// Returns the 3D curve of `edge_index` trimmed to its active parameter range.
    Curve edge_curve(int edge_index) const;

    /// Returns the 2D pcurve of `use` trimmed to its active parameter range.
    Curve2d pcurve(const BRepCurveOnSurface& use, bool second = false) const;

    /// Returns the 3D curve of `edge_index` over its active range as a `NurbsCurve`.
    NurbsCurve edge_nurbs(int edge_index) const;

    /// Returns the 2D pcurve of `use` over its active range as a `NurbsCurve`.
    NurbsCurve pcurve_nurbs(const BRepCurveOnSurface& use, bool second = false) const;

    /// Returns true when any edge or pcurve binding restricts its curve to a sub-range.
    bool has_ranges() const;

    /// Returns a copy where every ranged edge and pcurve owns an independent trimmed curve.
    BRep unshared() const;

    /// Returns true when every surface, 3D curve, and pcurve is already a NURBS object.
    bool is_freeform() const;

    /// Returns true when every geometry entry is NURBS and no edge or pcurve uses a sub-range.
    bool is_nurbs() const;

    /// Converts all surfaces, curves, and pcurves to range-free NURBS form.
    BRep as_nurbs(bool unit_lengths = true) const;

    /// Raises edge and vertex tolerances to cover 3D/pcurve deviations and returns the maximum.
    double update_tolerances();

    /// Computes solid volume from the cached boundary tessellation.
    double volume() const;

    /// Integrates exact solid volume directly over trimmed faces within `tolerance`.
    double volume_exact(double tolerance = 1e-7) const;

    /// Computes minimum distance and closest point pair between this BRep and `other`.
    std::tuple<double, Point, Point> distance_to_brep(
        const BRep& other,
        double tolerance = 1e-7
    ) const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Building
    // ═══════════════════════════════════════════════════════════════════════════

    /// Appends `srf` to the surface pool and returns its index.
    int add_surface(const Surface& srf);

    /// Appends `crv` to the 3D curve pool and returns its index.
    int add_curve_3d(const Curve& crv);

    /// Appends `crv` to the 2D pcurve pool and returns its index.
    int add_curve_2d(const Curve2d& crv);

    /// Appends a vertex at `pt` with `tolerance` and returns its index.
    int add_vertex(const Point& pt, double tolerance = 0.0);

    /// Appends an edge (`curve_3d_index < 0` marks a degenerated edge) and returns its index.
    int add_edge(
        int curve_3d_index,
        int start_vertex,
        int end_vertex,
        double tolerance = 0.0,
        const std::array<double, 2>& range = {0.0, 0.0}
    );

    /// Attaches or replaces the pcurve binding of `edge_index` on `surface_index`.
    void add_pcurve(
        int edge_index,
        int surface_index,
        int curve_2d_index,
        int curve_2d_index_2 = -1,
        const std::array<double, 2>& range = {0.0, 0.0},
        const std::array<double, 2>& range_2 = {0.0, 0.0}
    );

    /// Appends a wire from oriented `edges` and returns its index.
    int add_wire(const std::vector<BRepRef>& edges);

    /// Appends a face on `surface_index` bounded by `wires` and returns its index.
    int add_face(int surface_index, const std::vector<BRepRef>& wires, double tolerance = 0.0);

    /// Appends a shell from oriented `faces` and returns its index.
    int add_shell(const std::vector<BRepRef>& faces);

    /// Appends a solid from oriented `shells` and returns its index.
    int add_solid(const std::vector<BRepRef>& shells);

    // ═══════════════════════════════════════════════════════════════════════════
    // Meshing
    // ═══════════════════════════════════════════════════════════════════════════

    /// Returns the cached welded triangle mesh of all faces, rebuilding when geometry changes.
    const Mesh& mesh() const;

    /// Returns true when the cached mesh matches the current geometry fingerprint.
    bool has_mesh() const;

    /// Tessellates trimmed faces with chord `deflection` and angular limit `angle` (radians).
    Mesh tessellate(double deflection, double angle = 0.35) const;

    /// Returns one unwelded triangle mesh per face in face table order.
    std::vector<Mesh> face_meshes() const;

    /// Returns per-face meshes with an optional `(max_angle_deg, chord_factor)` quality override.
    std::vector<Mesh> face_meshes_q(
        bool has_quality,
        double max_angle_deg,
        double chord_factor
    ) const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Evaluation
    // ═══════════════════════════════════════════════════════════════════════════

    /// Evaluates the 3D point of `face_index` at surface parameters `(u, v)`.
    Point point_at(int face_index, double u, double v) const;

    /// Evaluates the outward-oriented surface normal of `face_index` at `(u, v)`.
    Vector normal_at(int face_index, double u, double v) const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Transformation
    // ═══════════════════════════════════════════════════════════════════════════

    /// Transforms surfaces, 3D curves, vertices, and scaled tolerances in place by `xform`.
    void transform(const Xform& xform);

    /// Returns a copy transformed by `xform`.
    BRep transformed(const Xform& xform) const;

    // ═══════════════════════════════════════════════════════════════════════════
    // Cutting
    // ═══════════════════════════════════════════════════════════════════════════

    /// Cuts the BRep by `plane`, keeping the half-space pointed to by `plane.z_axis()`.
    BRep cut_by_plane(const Plane& plane) const;

    /// Miter-offsets a convex planar solid by signed `distance`, returning empty on full erosion.
    BRep offset_convex(double distance, double tolerance = 1e-6) const;

    /// Computes the solid boolean union of this BRep and `other`.
    BRep boolean_union(const BRep& other, double tolerance = 1e-7) const;

    /// Computes the solid boolean intersection of this BRep and `other`.
    BRep boolean_intersection(const BRep& other, double tolerance = 1e-7) const;

    /// Subtracts solid `other` from this BRep.
    BRep boolean_difference(const BRep& other, double tolerance = 1e-7) const;

    /// Computes the solid symmetric difference (XOR) of this BRep and `other`.
    BRep boolean_xor(const BRep& other, double tolerance = 1e-7) const;

    /// Offsets a solid or shell BRep natively by signed `distance`.
    BRep offset(double distance, double tolerance = 1e-7, bool sharp = false) const;

    /// Hollows a solid with signed wall `thickness`, removing `openings` faces.
    BRep hollow(
        const std::vector<int>& openings,
        double thickness,
        double tolerance = 1e-7,
        bool sharp = false
    ) const;

    // ═══════════════════════════════════════════════════════════════════════════
    // JSON
    // ═══════════════════════════════════════════════════════════════════════════

    /// Serializes the BRep to an ordered JSON object.
    nlohmann::ordered_json jsondump() const;

    /// Deserializes a BRep from a JSON object.
    static BRep jsonload(const nlohmann::json& data);

    /// Serializes the BRep to a JSON string.
    std::string file_json_dumps() const;

    /// Deserializes a BRep from a JSON string.
    static BRep file_json_loads(const std::string& json_string);

    /// Writes the BRep to `filename` as formatted JSON.
    void file_json_dump(const std::string& filename) const;

    /// Reads a BRep from JSON file `filename`.
    static BRep file_json_load(const std::string& filename);

    // ═══════════════════════════════════════════════════════════════════════════
    // Protobuf
    // ═══════════════════════════════════════════════════════════════════════════

    /// Converts the BRep to its protobuf message representation.
    laika_proto::BRep to_proto() const;

    /// Constructs a BRep from its protobuf message representation.
    static BRep from_proto(const laika_proto::BRep& proto);

    /// Serializes the BRep to binary protobuf bytes.
    std::string pb_dumps() const;

    /// Deserializes a BRep from binary protobuf bytes.
    static BRep pb_loads(const std::string& data);

    /// Writes binary protobuf bytes of the BRep to `filename`.
    void pb_dump(const std::string& filename) const;

    /// Reads a BRep from binary protobuf file `filename`.
    static BRep pb_load(const std::string& filename);

    // ═══════════════════════════════════════════════════════════════════════════
    // String
    // ═══════════════════════════════════════════════════════════════════════════

    /// Returns a compact single-line summary string.
    std::string str() const;

    /// Returns a multi-line summary string including solid validity.
    std::string repr() const;

    /// Streams `brep.str()` to `os`.
    friend std::ostream& operator<<(std::ostream& os, const BRep& brep);
};

}
