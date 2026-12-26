#pragma once

#include "file_step.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <numbers>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace laika_cpp::file_step {

// ═══════════════════════════════════════════════════════════════════════════
// Parsed STEP AST
// ═══════════════════════════════════════════════════════════════════════════

/// Token kind of a parsed STEP entity parameter.
enum class StepTag {
    Ref, // Entity reference (#id).
    Num, // Real or integer literal.
    Str, // Single-quoted string literal.
    Enum, // Enumeration literal or typed wrapper identifier.
    List, // Parenthesized parameter list.
    Null, // Unset ($) or derived (*) value.
};

/// Single parameter value of a parsed STEP entity instance.
struct StepParam {
    StepTag tag = StepTag::Null; // Active value tag.
    int ref_id = 0; // Referenced entity id for Ref.
    double num = 0.0; // Numeric value for Num.
    std::string str; // String payload for Str or Enum.
    std::vector<StepParam> list; // Nested elements for List or typed Enum.
};

/// Single TYPE(params) record inside a simple or complex STEP entity.
struct StepSubEntity {
    std::string type; // Uppercase STEP entity type name.
    std::vector<StepParam> params; // Positional parameters in file order.
};

/// Parsed STEP entity holding one sub-entity or multiple complex parts.
struct StepEntity {
    std::vector<StepSubEntity> parts; // Sub-entities belonging to this instance.

    /// Return true when any sub-entity matches type name t.
    bool has(const std::string& t) const {
        for (const StepSubEntity& p : parts) {
            if (p.type == t)
                return true;
        }

        return false;
    }

    /// Return pointer to first sub-entity matching type t, or nullptr.
    const StepSubEntity* find(const std::string& t) const {
        for (const StepSubEntity& p : parts) {
            if (p.type == t)
                return &p;
        }

        return nullptr;
    }
};

/// Map of all parsed STEP entity instances indexed by numeric `#id`.
struct StepFile {
    std::unordered_map<int, StepEntity> entities; // Parsed entities keyed by STEP id.

    /// Return sorted entity ids containing a sub-entity of type t.
    std::vector<int> ids_of_type(const std::string& t) const {
        std::vector<int> out;
        for (const std::pair<const int, StepEntity>& kv : entities) {
            if (kv.second.has(t))
                out.push_back(kv.first);
        }

        std::sort(out.begin(), out.end());
        return out;
    }
};

inline constexpr double PI = std::numbers::pi; // Circle constant pi.
inline constexpr double PI_2 = 0.5 * std::numbers::pi; // Quarter-turn constant pi / 2.
inline constexpr int MAX_DEPTH = 8; // Maximum nested list recursion depth.
inline constexpr int NS = 17; // Default surface sample count per UV side.

/// Extracted degree, control point references, and knots of a B-spline curve.
struct CurveParams {
    int degree = 0; // Polynomial degree.
    std::vector<int> pt_refs; // Referenced CARTESIAN_POINT ids.
    std::vector<int> mults; // Knot multiplicities.
    std::vector<double> knots; // Distinct knot values.
};

/// Extracted degrees, control point id grid, and knots of a B-spline surface.
struct SurfaceParams {
    int u_deg = 0; // Polynomial degree along U.
    int v_deg = 0; // Polynomial degree along V.
    std::vector<std::vector<int>> ctrl_pts; // CARTESIAN_POINT id grid, rows along U.
    std::vector<int> u_mults; // Knot multiplicities along U.
    std::vector<int> v_mults; // Knot multiplicities along V.
    std::vector<double> u_knots; // Distinct knot values along U.
    std::vector<double> v_knots; // Distinct knot values along V.
};

/// Read and parse DATA sections of a STEP file from disk.
StepFile parse_step_file(const std::string& filepath);

/// Return first entity reference in params, or -1 if none exists.
int first_ref(const std::vector<StepParam>& params);

/// Return all top-level entity references in params in order.
std::vector<int> all_refs(const std::vector<StepParam>& params);

/// Return all entity references contained inside list parameters of params.
std::vector<int> list_refs(const std::vector<StepParam>& params);

/// Return all top-level numeric values in params in order.
std::vector<double> nums(const std::vector<StepParam>& params);

/// Return numeric values inside list parameter p.
std::vector<double> dbl_list(const StepParam& p);

/// Return matrix of numeric values from a list-of-lists parameter p.
std::vector<std::vector<double>> dbl_list_list(const StepParam& p);

/// Return coordinates from the first non-empty numeric list in params.
std::vector<double> coords(const std::vector<StepParam>& params);

/// Return boolean value of last enumeration flag in params, or fallback.
bool last_flag(const std::vector<StepParam>& params, bool fallback);

/// Extract B-spline curve parameters and implicit or explicit knots from entity e.
std::optional<CurveParams> curve_params(const StepEntity& e);

/// Extract B-spline surface parameters and implicit or explicit knots from entity e.
std::optional<SurfaceParams> surface_params(const StepEntity& e);

/// Repeat each distinct knot value in vals by its multiplicity in mults.
std::vector<double> expand_knots(const std::vector<double>& vals, const std::vector<int>& mults);

/// Strip outer clamped end knots from a full STEP knot vector.
std::vector<double> internal_from_full(const std::vector<double>& full);

/// Sample n points uniformly across the parameter domain of curve nc.
inline std::vector<Point> sample_nurbs(const NurbsCurve& nc, int n) {
    double tmin = 0.0;
    double tmax = 0.0;
    std::tie(tmin, tmax) = nc.domain();

    std::vector<Point> pts;
    for (int i = 0; i < n; i++) {
        double t = tmin;
        if (n > 1)
            t = tmin + (tmax - tmin) * i / (n - 1);
        pts.push_back(nc.point_at(t));
    }

    return pts;
}

/// Build degree-1 polyline NURBS curve of dimension dim through pts.
inline NurbsCurve polyline_nurbs(const std::vector<Point>& pts, int dim) {
    const int n = static_cast<int>(pts.size());
    if (n < 2)
        return NurbsCurve();

    NurbsCurve nc(
        dim,
        false,
        2,
        n
    );
    for (int i = 0; i < n; i++) {
        nc.m_nurbsknot[i] = static_cast<double>(i);
        if (!nc.set_cv(i, pts[i]))
            return NurbsCurve();
    }

    return nc;
}

/// Detect UV periods of a projection NURBS surface.
std::pair<double, double> surface_periods(const NurbsSurface& proj_srf);

// ═══════════════════════════════════════════════════════════════════════════
// Surface and loop intermediate structures
// ═══════════════════════════════════════════════════════════════════════════

/// Right-handed 3D coordinate frame parsed from AXIS2_PLACEMENT_3D.
struct Axis2 {
    Point origin = Point(0, 0, 0); // Frame origin point.
    Vector ax = Vector(1, 0, 0); // Unit X axis.
    Vector ay = Vector(0, 1, 0); // Unit Y axis.
    Vector az = Vector(0, 0, 1); // Unit Z axis.
    bool ok = false; // True when frame was successfully parsed.
};

/// Planar affine UV projector parameters.
struct Proj {
    int kind = 0; // Projector mode (0 none, 1 planar affine).
    Axis2 a; // Supporting plane frame.
    double u0 = 0.0; // U origin offset.
    double v0 = 0.0; // V origin offset.
};

/// Elementary analytic surface descriptor (cylinder, cone, sphere, or torus).
struct AnFace {
    int kind = 0; // Surface kind (2 cylinder, 3 cone, 4 sphere, 5 torus).
    Axis2 a; // Placement frame.
    double radius = 0.0; // Primary radius.
    double r2 = 0.0; // Cone semi-angle or torus minor radius.
};

/// Parsed FACE_BOUND or FACE_OUTER_BOUND loop descriptor.
struct Bound {
    bool is_outer = false; // True for FACE_OUTER_BOUND.
    bool orient = true; // Bound orientation flag.
    std::vector<int> oe_refs; // Referenced ORIENTED_EDGE ids.
};

/// Oriented face-loop edge with attached 2D pcurve awaiting wire assembly.
struct PendingEdge {
    int edge = -1; // BRep edge index.
    bool reversed = false; // True when loop traverses edge in reverse.
    NurbsCurve c2d; // Loop-oriented 2D pcurve.
    NurbsCurve along = {}; // Unreversed edge-oriented 2D pcurve when available.
};

/// Candidate loop edge carrying UV samples and optional fitted or source pcurve.
struct LoopEdge {
    int edge_idx = -1; // BRep edge index.
    bool reversed = false; // True when loop traverses edge in reverse.
    std::vector<Point> uv; // Sampled UV polyline points.
    NurbsCurve pc2d; // 2D parameter-space curve.
    bool exact = false; // True when pc2d is exact rather than fitted.
    bool source_pcurve = false; // True when pc2d came directly from STEP file.
    double error = INFINITY; // Uncertified source pcurve 3D deviation bound.
};

/// Trimming loop composed of ordered LoopEdge entries.
struct Loop {
    bool is_outer = false; // True when loop is the outer face boundary.
    bool projected = false; // True when UV coordinates came from 3D projection.
    std::vector<LoopEdge> edges; // Ordered loop edges.
};

/// Active rational quarter-arc chart window for an elementary analytic surface.
struct Window {
    int su0 = 0; // Starting quarter-arc index along U.
    int nsu = 0; // Number of quarter-arcs along U.
    int sv0 = 0; // Starting quarter-arc index along V.
    int nsv = 0; // Number of quarter-arcs along V.
    double t0 = 0.0; // Start of linear V domain.
    double t1 = 0.0; // End of linear V domain.
};

/// Unified read-only evaluator over either a NurbsSurface or general Surface.
struct SupportView {
    const NurbsSurface* nurbs = nullptr; // Direct NURBS surface pointer when active.
    const Surface* surface = nullptr; // General Surface pointer when active.

    /// Bind view to a NURBS surface.
    SupportView(const NurbsSurface& s) : nurbs(&s) {
    }

    /// Bind view to a general surface.
    SupportView(const Surface& s) : surface(&s) {
    }

    /// Return true when bound surface is valid.
    bool is_valid() const {
        if (nurbs != nullptr)
            return nurbs->is_valid();
        return surface != nullptr;
    }

    /// Evaluate 3D surface point at parameters (u, v).
    Point point(double u, double v) const {
        if (nurbs != nullptr)
            return Point(nurbs->point(u, v));
        return surface->point_at(u, v);
    }

    /// Return parameter domain along axis d (0 for U, 1 for V).
    std::pair<double, double> domain(int d) const {
        if (nurbs != nullptr)
            return nurbs->domain(d);
        return surface->domain(d);
    }

    /// Return UV periods of the bound surface.
    std::pair<double, double> periods() const {
        if (nurbs != nullptr)
            return surface_periods(*nurbs);
        return std::make_pair(surface->period(0), surface->period(1));
    }

    /// Evaluate surface point and partial derivatives up to order n at (u, v).
    std::vector<Vector> evaluate(double u, double v, int n) const {
        if (nurbs != nullptr)
            return nurbs->evaluate(u, v, n);
        return surface->evaluate(u, v, n);
    }

    /// Populate second-order surface jet array out at parameters (u, v).
    bool jet(
        double u,
        double v,
        int order,
        std::array<xyz, 6>& out
    ) const {
        (void)order;
        if (nurbs != nullptr) {
            return nurbs->jet(
                u,
                v,
                2,
                out
            );
        }

        const std::vector<Vector> d = surface->evaluate(u, v, 2);
        if (d.size() < 6)
            return false;

        for (int k = 0; k < 6; ++k)
            out[k] = xyz(d[k][0], d[k][1], d[k][2]);

        return true;
    }

    /// Return distinct knot span boundaries along axis d.
    std::vector<double> get_span_vector(int d) const {
        if (nurbs != nullptr)
            return nurbs->get_span_vector(d);

        int profile_axis = 1;
        if (surface->kind() == Surface::Kind::Extrusion)
            profile_axis = 0;

        const Curve& prof = surface->profile();
        if (prof.is_valid() && prof.kind() == Curve::Kind::Nurbs && d == profile_axis)
            return prof.nurbs().get_span_vector();

        return {surface->domain(d).first, surface->domain(d).second};
    }
};

/// Functor lifting 2D UV parameters onto 3D points of a SupportView.
struct SupportLift {
    SupportView view; // Bound surface view.

    /// Construct lift functor over SupportView v.
    explicit SupportLift(const SupportView& v) : view(v) {
    }

    /// Evaluate 3D point at UV coordinates (u, v).
    Point operator()(double u, double v) const {
        return view.point(u, v);
    }
};

/// Estimate worst 3D deviation between world curve and lifted 2D pcurve pc.
template <typename World, typename Pcurve, typename Lift>
inline double control_deviation(
    const World& world,
    const Pcurve& pc,
    const Lift& lift,
    int samples = 22
) {
    const std::pair<double, double> t = world.domain();
    const std::pair<double, double> s = pc.domain();
    double worst = 0.0;

    for (int k = 0; k <= samples; k++) {
        const double sk = s.first + (s.second - s.first) * k / samples;
        const double tk = t.first + (t.second - t.first) * k / samples;
        const Point q = pc.point_at(sk);
        const Point lifted = Point(lift(q[0], q[1]));
        worst = std::max(worst, lifted.distance(world.point_at(tk)));
    }

    return 1.00001 * worst;
}

class StepReader;

/// Convert analytic angle ang to rational quarter-arc chart coordinate U.
double chart_u_of_angle(double ang, int q0);

/// Convert rational quarter-arc chart coordinate u back to angle in radians.
double angle_of_chart_u(double u, int q0);

/// Project 3D point p onto analytic surface parameters (s, t) with validity flag.
std::tuple<double, double, bool> an_st_of(const AnFace& an, const Point& p);

/// Evaluate 3D point on analytic surface an at parameters (s, t).
Point an_eval(const AnFace& an, double s, double t);

/// Return true when point p lies within preci of a sphere pole or cone apex.
bool an_pole_near(const AnFace& an, const Point& p, double preci);

/// Project 3D point pt onto planar affine UV coordinates.
std::pair<double, double> project(const Proj& pr, const Point& pt);

/// Construct rational NURBS circular or elliptical arc between vs and ve.
NurbsCurve circle_nurbs(
    const Axis2& a,
    double rad,
    const Point& vs,
    const Point& ve,
    int requested_spans = 0,
    bool force_open = false,
    double rad2 = 0.0
);

/// Project 3D NURBS curve c3 onto planar UV frame as an exact 2D NURBS curve.
NurbsCurve exact_pcurve(const Proj& proj, const NurbsCurve& c3);

/// Parse FACE_BOUND or FACE_OUTER_BOUND entity bid into a Bound record.
std::optional<Bound> bound_loop(const StepReader& r, int bid);

/// Return VERTEX_POINT id of a VERTEX_LOOP bound bid, or -1 if not a vertex loop.
int vertex_loop_ref(const StepReader& r, int bid);

/// Return (EDGE_CURVE id, orientation) of ORIENTED_EDGE entity oe_id.
std::pair<int, bool> oriented_edge(const StepReader& r, int oe_id);

/// Return referenced child entity ids of EDGE_CURVE entity ec_ref.
std::vector<int> edge_refs(const StepReader& r, int ec_ref);

/// Return 3D curve geometry entity id of EDGE_CURVE entity ec_ref.
int edge_geom_id(const StepReader& r, int ec_ref);

/// Return (umin, umax, vmin, vmax) bounding box across all sampled loops.
std::tuple<double, double, double, double> loops_bounds(const std::vector<Loop>& loops);

/// Mark largest-area loop as outer boundary when no outer bound was flagged.
void pick_outer_loop(std::vector<Loop>& loops);

/// Move outer boundary loop to index 0 of loops.
void outer_first(std::vector<Loop>& loops);

/// Unwrap periodic UV jumps between consecutive edges around each loop.
void chain_loops(
    std::vector<Loop>& loops,
    const SupportView& srf,
    double tau_u,
    double tau_v
);

/// Insert missing periodic seam edges into open winding loops.
void split_seams(
    std::vector<Loop>& loops,
    double tau_u,
    double tau_v,
    const SupportView* support = nullptr
);

/// Shift loops by whole periods into the parameter domain of NURBS surface srf.
void domain_loops(
    std::vector<Loop>& loops,
    const NurbsSurface& srf,
    double tau_u,
    double tau_v
);

/// Shift inner hole loops by whole U periods inside the outer loop span.
void center_inner_loops(std::vector<Loop>& loops, double tau_u);

/// Convert LoopEdge list of loop lp into PendingEdge records.
std::vector<PendingEdge> pending_of(const Loop& lp);

/// Project sampled 3D curve points onto UV coordinates of proj or proj_srf.
std::vector<Point> uv_of_samples(
    const Proj& proj,
    const NurbsSurface& proj_srf,
    const std::vector<Point>& samples
);

/// Evaluate analytic surface an at rational chart point q within window w.
Point chart_eval(const AnFace& an, const Window& w, const Point& q);

/// Align azimuth angles at polar vertices and insert polar lune connectors.
void align_at_poles(
    Loop& lp,
    const AnFace& an,
    bool outer,
    bool fallback_lune,
    const std::function<bool(const LoopEdge&)>& leaves_pole
);

/// Convert analytic loop UV chains into rational quarter-arc chart coordinates.
std::vector<std::vector<Point>> analytic_chains(
    const Loop& lp,
    const AnFace& an,
    const Window& w,
    const std::function<bool(const LoopEdge&)>& leaves_pole
);

/// Compute rational quarter-arc chart window covering analytic surface loops.
std::optional<Window> analytic_window(const std::vector<Loop>& loops, const AnFace& an);

/// Return oriented (EDGE_CURVE id, reversed) pairs around face bound b.
std::vector<std::pair<int, bool>> bound_uses(
    const StepReader& r,
    const Bound& b,
    bool same_sense
);

/// Concatenate two compatible NURBS curves end-to-end into one curve.
NurbsCurve joined(const NurbsCurve& a, const NurbsCurve& b);

/// Trim self-overlapping loop artifact off projected curve c between vs and ve.
bool remove_loop(
    NurbsCurve& c,
    const Proj& proj,
    const Point& vs,
    const Point& ve,
    double tol
);

/// Estimate upper bounds on first partial derivative magnitudes of NURBS surface s.
std::array<double, 2> partial_bounds(const NurbsSurface& s);

/// Refine surface UV preimage of 3D point p by damped Newton iteration from guess.
Point newton_uv(
    const NurbsSurface& srf,
    const Point& p,
    const Point& guess,
    double tau_u,
    double tau_v
);

/// Compute rational chart UV preimage of 3D point p on analytic surface an.
Point analytic_uv(
    const AnFace& an,
    const Window& w,
    const Point& p,
    const Point& guess
);

/// Orient connected shell face references consistently across shared edges.
void orient_shell(const BRep& brep, std::vector<BRepRef>& faces);

// ═══════════════════════════════════════════════════════════════════════════
// STEP entity reader and BRep builder
// ═══════════════════════════════════════════════════════════════════════════

/// Cached geometric entity evaluator over a parsed StepFile.
class StepReader {
    const StepFile& sf; // Parsed STEP entity table.
    std::unordered_map<int, Point> pt_cache; // Cached CARTESIAN_POINT values by id.
    std::unordered_map<int, Vector> dir_cache; // Cached normalized DIRECTION vectors by id.
    std::unordered_map<int, Axis2> ax_cache; // Cached AXIS2_PLACEMENT_3D frames by id.
    std::unordered_map<int, NurbsSurface> offset_srf_cache; // Cached fitted offset surfaces by id.
    mutable std::optional<double> file_uncertainty; // Cached global length uncertainty.

public:

    /// Construct reader over parsed StepFile s.
    explicit StepReader(const StepFile& s) : sf(s) {
    }

    /// Extract numeric arguments from a measure sub-entity.
    static std::vector<double> measure_nums(const StepSubEntity* sub);

    /// Return file plane-angle conversion factor to radians.
    double angle_unit() const;

    /// Return file length uncertainty tolerance.
    double uncertainty() const;

    /// Lookup parsed entity by id, or return nullptr if absent.
    const StepEntity* get(int id) const;

    /// Evaluate and cache 3D or 2D CARTESIAN_POINT entity id.
    Point get_point(int id);

    /// Evaluate VERTEX_POINT coordinates for entity id, if valid.
    std::optional<Point> get_vertex_point(int id);

    /// Evaluate and cache normalized DIRECTION vector for entity id.
    Vector get_direction(int id);

    /// Evaluate and cache AXIS2_PLACEMENT_3D or 2D placement frame for entity id.
    Axis2 get_axis2(int id);

    /// Build NURBS curve from B-spline curve entity id.
    NurbsCurve get_nurbs_curve(int id);

    /// Unwrap chain of OFFSET_SURFACE entities into (base surface id, total offset).
    std::pair<int, double> resolve_offset(int id) const;

    /// Fit NURBS surface approximating an offset of basis by distance within tol.
    static NurbsSurface fit_offset_nurbs_surface(
        const NurbsSurface& basis,
        double distance,
        double tol
    );

    /// Build NURBS surface from B-spline or offset surface entity id.
    NurbsSurface get_nurbs_surface(int id);

    /// Return SURFACE_CURVE or SEAM_CURVE sub-entity of curve_id, or nullptr.
    const StepSubEntity* surface_curve(int curve_id) const;

    /// Unwrap SURFACE_CURVE wrapper to its underlying 3D basis curve id.
    int basis_curve_of(int curve_id) const;

    /// Sample n 3D points along STEP curve entity curve_id between v_start and v_end.
    std::vector<Point> sample_curve(
        int curve_id,
        const Point& v_start,
        const Point& v_end,
        int n
    );

    /// Build planar UV projector for STEP surface entity surface_id.
    Proj get_projector(int surface_id);

    /// Construct NURBS patch covering [u0, u1] x [v0, v1] of surface id.
    NurbsSurface fill_surface(
        int id,
        double u0,
        double u1,
        double v0,
        double v1
    );

    /// Convert STEP curve entity curve_id into native Curve representation.
    std::optional<Curve> curve_of(int curve_id, int depth = 0);

    /// Convert profile or directrix STEP curve curve_id for a swept surface.
    std::optional<Curve> swept_curve_of(int curve_id, int depth = 0);

    /// Offset an extrusion or revolution surface by distance within tolerance tol.
    static Surface offset_swept(
        const Surface& s,
        double distance,
        double tol,
        std::optional<double> p_hint = std::nullopt
    );

    /// Parse SURFACE_OF_LINEAR_EXTRUSION or SURFACE_OF_REVOLUTION with UV scales.
    std::optional<std::tuple<Surface, double, double>> swept_surface(
        int id,
        const Point* hint_pt = nullptr
    );

    /// Parse elementary analytic surface entity id and optional orientation flip.
    AnFace get_analytic_srf(int id, bool* flip_sense = nullptr);

    /// Read 2D circle placement frame inside DEFINITIONAL_REPRESENTATION id.
    Axis2 pcurve_circle_axis(int id);

    /// Extract 2D circular pcurve matching 3D world curve from STEP pcurve_id.
    NurbsCurve source_circle_pcurve(
        int geometry_id,
        int pcurve_id,
        const NurbsCurve& world
    );

    /// Read 2D line origin and scaled direction from STEP LINE entity id.
    std::optional<std::pair<Point, Vector>> line_of(int id);

    /// Extract 2D linear pcurve matching 3D world curve from STEP pcurve_id.
    NurbsCurve source_line_pcurve(
        int geometry_id,
        int pcurve_id,
        const NurbsCurve& world
    );

    /// Build trimmed 2D NURBS pcurve from TRIMMED_CURVE entity id.
    NurbsCurve trimmed_pcurve(int id);

    /// Collect all 2D pcurves associated with geometry_id on surface_id.
    std::vector<NurbsCurve> original_pcurves(
        int geometry_id,
        int surface_id,
        const NurbsCurve& world
    );
};

/// Topological and geometric assembler building a native BRep from STEP shells.
class BRepBuilder {
    StepReader& r; // Underlying STEP entity reader.
    double tolerance = 0.0; // File length uncertainty tolerance.
    BRep brep; // Native BRep under construction.
    std::unordered_map<int, int> vmap; // BRep vertex index by VERTEX_POINT id.
    std::unordered_map<int, int> emap; // BRep edge index by EDGE_CURVE id.
    std::vector<BRepRef> face_refs; // Assembled oriented face references.
    std::map<int, std::tuple<int, int, double>> splits; // Seam-split edge piece map.
    std::map<int, Surface> forms; // Exact analytic surfaces keyed by BRep surface index.
    std::map<int, double> vertex_reach; // Known vertex endpoint reach from prior pass.
    std::map<int, double> held_tolerance; // Accumulated vertex tolerance across faces.
    std::vector<std::pair<int, double>> lacking; // Degenerate B-spline vertices needing reach.

public:
    std::map<int, double> reach; // Observed maximum curve endpoint gap per vertex.
    std::map<int, double> line_gaps; // Observed straight-pcurve deviation per edge.

    /// Construct builder over reader with base precision and optional prior vertex reach.
    BRepBuilder(
        StepReader& reader,
        double precision,
        std::map<int, double> known = {}
    )
        : r(reader),
          tolerance(precision),
          vertex_reach(std::move(known)) {
    }

    /// Return true when degenerate B-spline vertex tolerances require a second pass.
    bool reread() const;

    /// Attach 2D pcurve c2 to edge on surface si for given traversal orientation.
    void attach_pcurve(
        int edge,
        int si,
        int c2,
        bool reversed_use
    );

    /// Close small UV gap between adjacent pcurve endpoints on surface srf.
    bool close_uv_gap_pair(
        const Surface& srf,
        int e1_idx,
        bool r1,
        NurbsCurve& c1,
        bool c1_at_start,
        int e2_idx,
        bool r2,
        NurbsCurve& c2,
        bool c2_at_start
    );

    /// Trim or snap slightly crossing adjacent pcurves around a wire corner.
    void fix_intersecting_edges(
        int si,
        const BRepRef& er1,
        const BRepRef& er2,
        double corner,
        bool& current
    );

    /// Close UV endpoint gaps around all pending wire loops on surface si.
    void close_uv_gaps(int si, std::vector<std::vector<PendingEdge>>& loops);

    /// Create BRep wires and face on surface si from completed pending loops.
    void finish_face(
        int si,
        bool reversed_face,
        std::vector<std::vector<PendingEdge>> loops
    );

    /// Get or create BRep vertex for STEP VERTEX_POINT id vp_id.
    int get_vertex(int vp_id);

    /// Extract 3D trim point from a TRIMMED_CURVE trim selector parameter.
    std::optional<Point> cartesian_trim(const StepParam& selector);

    /// Return exact quarter-circle span count when endpoints match a quarter multiple.
    int trimmed_circle_quarter_count(
        const Axis2& axis,
        double radius,
        const Point& start,
        const Point& end
    ) const;

    /// Build trimmed circular or elliptical NURBS arc from TRIMMED_CURVE sub-entity.
    NurbsCurve trimmed_circle(
        const StepSubEntity& trim,
        const Point& start,
        const Point& end,
        bool edge_sense
    );

    /// Trim NURBS curve c to segment between endpoints vs and ve.
    NurbsCurve trimmed_to(
        NurbsCurve c,
        const Point& vs,
        const Point& ve
    ) const;

    /// Build oriented 3D NURBS curve for STEP edge geometry between vs and ve.
    NurbsCurve edge_curve(
        int curve_id,
        const Point& vs,
        const Point& ve,
        bool edge_sense,
        int depth = 0
    );

    /// Get or create BRep edge for STEP EDGE_CURVE id ec_id.
    int get_edge(int ec_id);

    /// Certify source pcurve or fit replacement 2D pcurve for edge on srf.
    NurbsCurve use_pcurve(
        int edge,
        bool reversed,
        const SupportView& srf,
        const std::function<Point(const Point&, const Point&)>& pre,
        const std::vector<Point>& seeds,
        const NurbsCurve& file = NurbsCurve(),
        double file_error = INFINITY
    );

    /// Sample unwrapped analytic (s, t) coordinates along edge in loop lp.
    std::vector<Point> use_st(
        const AnFace& an,
        const Loop& lp,
        int edge,
        bool reversed
    );

    /// Build vertical iso-U seam 2D curve at angle s between points a and b.
    static NurbsCurve seam_curve(
        const AnFace& an,
        double s,
        const Point& a,
        const Point& b,
        bool up = true
    );

    /// Record normalized split parameter t on edge for seam insertion.
    bool split_edge(int edge, double t);

    /// Split edge where it passes through an interior sphere pole or cone apex.
    void split_at_poles(int edge, const AnFace& an);

    /// Split loop edge crossing periodic seam angle s on analytic surface an.
    void split_at_angle(Loop& lp, const AnFace& an, double s);

    /// Return ordered BRep edge piece indices after seam splitting.
    std::vector<int> pieces(int edge, bool reversed) const;

    /// Materialize all recorded edge splits across wires and pcurves in brep.
    void apply_splits();

    /// Find existing vertex near point p among edges of bound_refs, or create one.
    int bound_vertex(const std::vector<int>& bound_refs, const Point& p);

    /// Weld zero-area two-edge duplicate-curve digon faces onto a single shared edge.
    void weld_digon_sliver_faces(StepIds& ids);

    /// Collapse tolerance-subsumed spot micro-edges into their midpoint vertex ball.
    void collapse_spot_micro_edges();

    /// Remove split parent edges from exported StepIds mapping.
    void drop_split_edges(StepIds& ids);

    /// Connect open winding loops across periodic seams on analytic surface an.
    void join_seamless(
        std::vector<Loop>& loops,
        const AnFace& an,
        const std::vector<int>& bound_refs = {}
    );

    /// Synthesize missing natural polar or periodic boundary loops on analytic face.
    void add_natural_bound(
        std::vector<Loop>& loops,
        const AnFace& an,
        const std::vector<int>& bound_refs
    );

    /// Return true when loop edge le departs from a pole or apex of an.
    bool leaves_pole(
        const AnFace& an,
        const LoopEdge& le,
        double precision
    ) const;

    /// Build unwrapped UV loops and working precision for an elementary analytic face.
    std::vector<Loop> analytic_loops(
        const std::vector<int>& bound_refs,
        bool same_sense,
        const AnFace& an,
        double& precision
    );

    /// Build certified 2D pcurves on rational NURBS chart srf for analytic loop lp.
    std::vector<PendingEdge> analytic_pending(
        const Loop& lp,
        const AnFace& an,
        const Window& w,
        const NurbsSurface& srf,
        double precision
    );

    /// Assemble and append a face backed by elementary analytic surface an.
    void add_face_analytic(
        const std::vector<int>& bound_refs,
        bool same_sense,
        const AnFace& an
    );

    /// Lookup 3D point of STEP VERTEX_POINT entity vp_id.
    Point step_point_of(int vp_id);

    /// Match point q to a vertex among vl_vertex_ids within tol, or create new vertex.
    int topo_vertex_at(
        const std::vector<int>& vl_vertex_ids,
        const Point& q,
        double tol
    );

    /// Build full-domain NURBS surface for a face bounded solely by VERTEX_LOOPs.
    NurbsSurface vertex_loop_surface(int surface_ref);

    /// Build closed seam-and-pole wire for a doubly closed or polar VERTEX_LOOP face.
    std::vector<PendingEdge> pole_wire(
        const NurbsSurface& srf,
        const std::vector<Point>& grid,
        const std::vector<int>& vl_vertex_ids,
        double tol
    );

    /// Build boundary wire along natural UV borders of a closed VERTEX_LOOP surface.
    std::vector<PendingEdge> seam_wire(
        const NurbsSurface& srf,
        const std::vector<Point>& grid,
        const std::vector<int>& vl_vertex_ids,
        double tol
    );

    /// Assemble a face whose bounds are exclusively VERTEX_LOOP entities.
    bool add_face_vertex_loop(
        const std::vector<int>& vl_vertex_ids,
        int surface_ref,
        bool same_sense
    );

    /// Collect VERTEX_POINT ids from all VERTEX_LOOP bounds in bound_refs.
    std::vector<int> vertex_loop_ids(const std::vector<int>& bound_refs) const;

    /// Select index of forward seam pcurve from a pair of candidate seam pcurves.
    static int forward_seam(const std::vector<NurbsCurve>& curves);

    /// Find parameter on 2D pcurve pc whose lifted 3D point lies nearest to p.
    static double nearest_parameter(
        const NurbsCurve& pc,
        const SupportView& support,
        const Point& p
    );

    /// Refine UV preimage of point p on swept surface s near guess.
    static Point local_swept_uv(
        const Surface& s,
        const Point& p,
        const Point& guess,
        bool axial_p
    );

    /// Trim oversized source pcurve pc to match endpoints of 3D edge curve world.
    NurbsCurve trim_loose_pcurve(
        const NurbsCurve& pc,
        const NurbsCurve& world,
        const SupportView& support,
        bool whole_loop,
        int edge
    ) const;

    /// Retrieve and validate original STEP 2D pcurve on NURBS surface support.
    std::optional<NurbsCurve> source_pcurve(
        int edge,
        int geometry_id,
        int surface_id,
        const NurbsSurface& support,
        bool forward,
        bool seam,
        bool whole_loop,
        double& error
    );

    /// Shift closed NURBS surface seam away from interior pcurves when needed.
    NurbsSurface seam_off_pcurves(
        const std::vector<int>& bound_refs,
        int surface_ref,
        bool same_sense,
        const NurbsSurface& srf
    );

    /// Build projected and source-pcurve UV loops for a B-spline or planar face.
    void projected_loops(
        const std::vector<int>& bound_refs,
        const Proj& proj,
        const NurbsSurface& proj_srf,
        int surface_ref,
        bool same_sense,
        std::vector<Loop>& loops
    );

    /// Return current effective tolerance of BRep vertex.
    double vertex_tolerance(int vertex) const;

    /// Update edge and vertex tolerances from pcurve deviation on support.
    void hold(const PendingEdge& use, const SupportView& support);

    /// Return true when 3D point p lies on a collapsed pole boundary of s.
    static bool at_pole(
        const NurbsSurface& s,
        const Point& p,
        double reach
    );

    /// Compute working face tolerance across all edges of loops.
    double face_precision(const std::vector<Loop>& loops) const;

    /// Build certified 2D pcurves for projected loop on NURBS surface support.
    std::vector<PendingEdge> projected_pending(
        const Loop& loop,
        const NurbsSurface& support,
        double precision
    );

    /// Retrieve and scale original STEP 2D pcurve on swept surface support.
    std::optional<NurbsCurve> swept_source_pcurve(
        int edge,
        int geometry_id,
        int surface_id,
        const Surface& support,
        double tau_u,
        double tau_v,
        double us,
        double vs,
        bool forward,
        bool seam,
        bool whole_loop,
        double& error
    );

    /// Split and connect seamless periodic loops on swept surface s.
    void join_seamless_swept(std::vector<Loop>& loops, const Surface& s);

    /// Assemble and append a face backed by extrusion or revolution surface s.
    void add_face_swept(
        const std::vector<int>& bound_refs,
        int surface_ref,
        bool same_sense,
        Surface s,
        double u_scale,
        double v_scale
    );

    /// Assemble and append a planar or B-spline face by UV projection.
    void add_face_projected(
        const std::vector<int>& bound_refs,
        int surface_ref,
        bool same_sense
    );

    /// Build native analytic Surface over rational quarter-arc chart window.
    static Surface form_of(
        const AnFace& an,
        int su0,
        int nsu,
        double t0,
        double t1,
        int sv0,
        int nsv
    );

    /// Convert STEP curve curve_id using current builder tolerance.
    std::optional<Curve> curve_of(int curve_id);

    /// Replace temporary rational NURBS charts with exact analytic surfaces and curves.
    void to_analytic(const StepIds& ids);

    /// Refine cone apex or radius when STEP face bounds constrain cone geometry.
    void cone_through_bounds(const std::vector<int>& bound_refs, AnFace& an);

    /// Parse and append STEP ADVANCED_FACE or FACE_SURFACE entity face_id.
    void add_face(int face_id);

    /// Raise edge and vertex tolerances to cover curve and pcurve at the same parameter after face assembly.
    void same_parameter(
        const std::vector<int>& bound_refs,
        int surface_ref,
        bool same_sense,
        const AnFace& an
    );

    /// Build oriented solid or shell BRep from STEP shell_id and face ids.
    BRep build_from_shell(
        int shell_id,
        const std::vector<int>& faces,
        StepIds& ids
    );
};

}
