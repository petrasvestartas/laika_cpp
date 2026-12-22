#pragma once

#include "file_step.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace laika_cpp::file_step {

enum class StepTag {
    Ref, // Entity reference.
    Num, // Real or integer.
    Str, // Quoted string.
    Enum, // Enum literal or bare identifier; a typed value TYPE(x) keeps x in list.
    List, // Parenthesised list.
    Null, // Unset or derived value.
};

/// One parameter of an entity instance.
struct StepParam {
    StepTag tag = StepTag::Null; // Which member is set.
    int ref_id = 0; // Entity id for Ref.
    double num = 0.0; // Value for Num.
    std::string str; // Text for Str and Enum.
    std::vector<StepParam> list; // Items for List.
};

/// One TYPE(params) part of an entity instance.
struct StepSubEntity {
    std::string type; // Entity type name.
    std::vector<StepParam> params; // Parameters in file order.
};

/// One entity: a single part for a simple instance, several for a complex one.
struct StepEntity {
    std::vector<StepSubEntity> parts; // Sub-entities of the instance.

    /// Return whether any sub-entity carries type t.
    bool has(const std::string& t) const {

        for (const StepSubEntity& p : parts)
            if (p.type == t)
                return true;

        return false;
    }

    /// Return the first sub-entity of type t, or null.
    const StepSubEntity* find(const std::string& t) const {

        for (const StepSubEntity& p : parts)
            if (p.type == t)
                return &p;

        return nullptr;
    }
};

/// Entities of a parsed file by id.
struct StepFile {
    std::unordered_map<int, StepEntity> entities; // Entities by id.

    /// Return the sorted ids of every entity carrying type t.
    std::vector<int> ids_of_type(const std::string& t) const {

        std::vector<int> out;

        for (const std::pair<const int, StepEntity>& kv : entities)
            if (kv.second.has(t))
                out.push_back(kv.first);

        std::sort(out.begin(), out.end());

        return out;
    }
};

inline constexpr double PI = 3.14159265358979323846; // Circle constant.
inline constexpr double PI_2 = 1.5707963267948966; // Quarter turn.
inline constexpr int MAX_DEPTH = 8; // Deepest list nesting parsed recursively.
inline constexpr int NS = 17; // Samples per side of a surface grid.

struct CurveParams {
    int degree = 0; // Polynomial degree.
    std::vector<int> pt_refs; // CARTESIAN_POINT ids.
    std::vector<int> mults; // Knot multiplicities.
    std::vector<double> knots; // Distinct knot values.
};

/// Degrees, control point id grid and knots of a B-spline surface entity.
struct SurfaceParams {
    int u_deg = 0; // Degree in u.
    int v_deg = 0; // Degree in v.
    std::vector<std::vector<int>> ctrl_pts; // CARTESIAN_POINT ids, rows along u.
    std::vector<int> u_mults; // Knot multiplicities in u.
    std::vector<int> v_mults; // Knot multiplicities in v.
    std::vector<double> u_knots; // Distinct knot values in u.
    std::vector<double> v_knots; // Distinct knot values in v.
};

StepFile parse_step_file(const std::string& filepath);
int first_ref(const std::vector<StepParam>& params);
std::vector<int> all_refs(const std::vector<StepParam>& params);
std::vector<int> list_refs(const std::vector<StepParam>& params);
std::vector<double> nums(const std::vector<StepParam>& params);
std::vector<double> dbl_list(const StepParam& p);
std::vector<std::vector<double>> dbl_list_list(const StepParam& p);
std::vector<double> coords(const std::vector<StepParam>& params);
bool last_flag(const std::vector<StepParam>& params, bool fallback);
std::optional<CurveParams> curve_params(const StepEntity& e);
std::optional<SurfaceParams> surface_params(const StepEntity& e);
std::vector<double> expand_knots(const std::vector<double>& vals, const std::vector<int>& mults);
std::vector<double> internal_from_full(const std::vector<double>& full);

/// n points evenly spaced in parameter over the curve domain.
inline std::vector<Point> sample_nurbs(const NurbsCurve& nc, int n) {

    double tmin = 0.0;
    double tmax = 0.0;
    std::tie(tmin, tmax) = nc.domain();

    std::vector<Point> pts;

    for (int i = 0; i < n; i++)
        pts.push_back(nc.point_at(n > 1 ? tmin + (tmax - tmin) * i / (n - 1) : tmin));

    return pts;
}

/// Degree-1 curve through the points with integer knots, dim 2 or 3; invalid for fewer than two points.
inline NurbsCurve polyline_nurbs(const std::vector<Point>& pts, int dim) {

    const int n = (int)pts.size();

    if (n < 2)
        return NurbsCurve();

    NurbsCurve nc(dim, false, 2, n);

    for (int i = 0; i < n; i++) {
        nc.m_nurbsknot[i] = (double)i;

        if (!nc.set_cv(i, pts[i]))
            return NurbsCurve();
    }

    return nc;
}

std::pair<double, double> surface_periods(const NurbsSurface& proj_srf);

struct Axis2 {
    Point origin = Point(0, 0, 0); // Frame origin.
    Vector ax = Vector(1, 0, 0); // Frame x axis.
    Vector ay = Vector(0, 1, 0); // Frame y axis.
    Vector az = Vector(0, 0, 1); // Frame z axis.
    bool ok = false; // Whether the frame was read.
};

struct Proj {
    int kind = 0; // 0 none, 1 affine.
    Axis2 a; // Surface frame.
    double u0 = 0.0;
    double v0 = 0.0;
};

struct AnFace {
    int kind = 0; // 2 cylinder, 3 cone, 4 sphere, 5 torus.
    Axis2 a; // Surface frame.
    double radius = 0.0; // Main radius.
    double r2 = 0.0; // Cone semi-angle or torus minor radius.
};

struct Bound {
    bool is_outer = false; // Whether the bound is FACE_OUTER_BOUND.
    bool orient = true; // Bound orientation flag.
    std::vector<int> oe_refs; // ORIENTED_EDGE ids.
};

struct PendingEdge {
    int edge = -1; // Brep edge index.
    bool reversed = false; // Whether the edge runs against the loop.
    NurbsCurve c2d; // Parameter-space curve.
    NurbsCurve along = {}; // The curve in the edge's direction when it came so, stored without reversing it twice (not exact in floating point).
};

struct LoopEdge {
    int edge_idx = -1; // Brep edge index.
    bool reversed = false; // Whether the edge runs against the loop.
    std::vector<Point> uv; // Sampled uv points.
    NurbsCurve pc2d; // Parameter-space curve.
    bool exact = false; // Whether pc2d is exact rather than sampled.
    bool source_pcurve = false; // Original chart; never shift only its UV samples.
    double error = INFINITY; // Deviation of a file pcurve that is not certified, the fit's fallback.
};

struct Loop {
    bool is_outer = false; // Whether the loop is the outer boundary.
    bool projected = false; // Whether the uv came from projection.
    std::vector<LoopEdge> edges; // Edges in traversal order.
};

struct Window {
    int su0 = 0; // First quarter arc in u.
    int nsu = 0; // Quarter arcs in u.
    int sv0 = 0; // First quarter arc in v.
    int nsv = 0; // Quarter arcs in v.
    double t0 = 0.0; // Start of the linear domain.
    double t1 = 0.0; // End of the linear domain.
};

struct SupportView {
    const NurbsSurface* nurbs = nullptr;
    const Surface* surface = nullptr;
    SupportView(const NurbsSurface& s) : nurbs(&s) {}
    SupportView(const Surface& s) : surface(&s) {}
    bool is_valid() const { return nurbs ? nurbs->is_valid() : surface != nullptr; }
    Point point(double u, double v) const { return nurbs ? Point(nurbs->point(u, v)) : surface->point_at(u, v); }
    std::pair<double, double> domain(int d) const { return nurbs ? nurbs->domain(d) : surface->domain(d); }
    std::pair<double, double> periods() const { return nurbs ? surface_periods(*nurbs) : std::make_pair(surface->period(0), surface->period(1)); }
    std::vector<Vector> evaluate(double u, double v, int n) const { return nurbs ? nurbs->evaluate(u, v, n) : surface->evaluate(u, v, n); }
    bool jet(double u, double v, int, std::array<xyz, 6>& out) const {
        if (nurbs) return nurbs->jet(u, v, 2, out);
        const std::vector<Vector> d = surface->evaluate(u, v, 2);
        if (d.size() < 6) return false;
        for (int k = 0; k < 6; ++k) out[k] = xyz(d[k][0], d[k][1], d[k][2]);
        return true;
    }
    std::vector<double> get_span_vector(int d) const {
        if (nurbs) return nurbs->get_span_vector(d);
        if (surface->profile().is_valid() && surface->profile().kind() == Curve::Kind::Nurbs && d == (surface->kind() == Surface::Kind::Extrusion ? 0 : 1))
            return surface->profile().nurbs().get_span_vector();
        return {surface->domain(d).first, surface->domain(d).second};
    }
};

using Preimage = std::function<Point(const Point&, const Point&)>;

template <typename World, typename Pcurve, typename Lift>
inline double control_deviation(const World& world, const Pcurve& pc, const Lift& lift, int samples = 22) {

    const std::pair<double, double> t = world.domain(), s = pc.domain();
    double worst = 0.0;

    for (int k = 0; k <= samples; k++) {
        const Point q = pc.point_at(s.first + (s.second - s.first) * k / samples);
        worst = std::max(worst, Point(lift(q[0], q[1])).distance(world.point_at(t.first + (t.second - t.first) * k / samples)));
    }

    return 1.00001 * worst;
}


class StepReader;

double chart_u_of_angle(double ang, int q0);
double angle_of_chart_u(double u, int q0);
std::tuple<double, double, bool> an_st_of(const AnFace& an, const Point& p);
Point an_eval(const AnFace& an, double s, double t);
bool an_pole_near(const AnFace& an, const Point& p, double preci);
std::pair<double, double> project(const Proj& pr, const Point& pt);
NurbsCurve circle_nurbs(const Axis2& a, double rad, const Point& vs, const Point& ve,
                               int requested_spans = 0, bool force_open = false, double rad2 = 0.0);
NurbsCurve exact_pcurve(const Proj& proj, const NurbsCurve& c3);
std::optional<Bound> bound_loop(const StepReader& r, int bid);
int vertex_loop_ref(const StepReader& r, int bid);
std::pair<int, bool> oriented_edge(const StepReader& r, int oe_id);
std::vector<int> edge_refs(const StepReader& r, int ec_ref);
int edge_geom_id(const StepReader& r, int ec_ref);
std::tuple<double, double, double, double> loops_bounds(const std::vector<Loop>& loops);
void pick_outer_loop(std::vector<Loop>& loops);
void outer_first(std::vector<Loop>& loops);
void chain_loops(std::vector<Loop>& loops, const SupportView& srf, double tau_u, double tau_v);
void split_seams(std::vector<Loop>& loops, double tau_u, double tau_v, const SupportView* support = nullptr);
void domain_loops(std::vector<Loop>& loops, const NurbsSurface& srf, double tau_u, double tau_v);
void center_inner_loops(std::vector<Loop>& loops, double tau_u);
std::vector<PendingEdge> pending_of(const Loop& lp);
std::vector<Point> uv_of_samples(
    const Proj& proj,
    const NurbsSurface& proj_srf,
    const std::vector<Point>& samples
);
Point chart_eval(const AnFace& an, const Window& w, const Point& q);
void align_at_poles(Loop& lp, const AnFace& an, bool outer, bool fallback_lune, const std::function<bool(const LoopEdge&)>& leaves_pole);
std::vector<std::vector<Point>> analytic_chains(const Loop& lp, const AnFace& an, const Window& w, const std::function<bool(const LoopEdge&)>& leaves_pole);
std::optional<Window> analytic_window(const std::vector<Loop>& loops, const AnFace& an);
std::vector<std::pair<int, bool>> bound_uses(const StepReader& r, const Bound& b, bool same_sense);
NurbsCurve joined(const NurbsCurve& a, const NurbsCurve& b);
bool remove_loop(NurbsCurve& c, const Proj& proj, const Point& vs, const Point& ve, double tol);
std::array<double, 2> partial_bounds(const NurbsSurface& s);
Point newton_uv(const NurbsSurface& srf, const Point& p, const Point& guess, double tau_u, double tau_v);
Point analytic_uv(const AnFace& an, const Window& w, const Point& p, const Point& guess);
void orient_shell(const BRep& brep, std::vector<BRepRef>& faces);

class StepReader {
    const StepFile& sf; // Parsed file.
    std::unordered_map<int, Point> pt_cache; // Points by id.
    std::unordered_map<int, Vector> dir_cache; // Directions by id.
    std::unordered_map<int, Axis2> ax_cache; // Frames by id.
    std::unordered_map<int, NurbsSurface> offset_srf_cache; // Offset B-spline surfaces by id.
    mutable std::optional<double> file_uncertainty; // uncertainty(), found once.
public:
    explicit StepReader(const StepFile& s) : sf(s) {}
    static std::vector<double> measure_nums(const StepSubEntity* sub);
    double angle_unit() const;
    double uncertainty() const;
    const StepEntity* get(int id) const;
    Point get_point(int id);
    std::optional<Point> get_vertex_point(int id);
    Vector get_direction(int id);
    Axis2 get_axis2(int id);
    NurbsCurve get_nurbs_curve(int id);
    std::pair<int, double> resolve_offset(int id) const;
    static NurbsSurface fit_offset_nurbs_surface(const NurbsSurface& basis, double distance, double tol);
    NurbsSurface get_nurbs_surface(int id);
    const StepSubEntity* surface_curve(int curve_id) const;
    int basis_curve_of(int curve_id) const;
    std::vector<Point> sample_curve(int curve_id, const Point& v_start, const Point& v_end, int n);
    Proj get_projector(int surface_id);
    NurbsSurface fill_surface(int id, double u0, double u1, double v0, double v1);
    std::optional<Curve> curve_of(int curve_id, int depth = 0);
    std::optional<Curve> swept_curve_of(int curve_id, int depth = 0);
    static Surface offset_swept(const Surface& s, double distance, double tol, std::optional<double> p_hint = std::nullopt);
    std::optional<std::tuple<Surface, double, double>> swept_surface(int id, const Point* hint_pt = nullptr);
    AnFace get_analytic_srf(int id, bool* flip_sense = nullptr);
    Axis2 pcurve_circle_axis(int id);
    NurbsCurve source_circle_pcurve(int geometry_id, int pcurve_id, const NurbsCurve& world);
    std::optional<std::pair<Point, Vector>> line_of(int id);
    NurbsCurve source_line_pcurve(int geometry_id, int pcurve_id, const NurbsCurve& world);
    NurbsCurve trimmed_pcurve(int id);
    std::vector<NurbsCurve> original_pcurves(int geometry_id, int surface_id, const NurbsCurve& world);
};

class BRepBuilder {
    StepReader& r; // Entity reader.
    double tolerance;
    BRep brep; // Brep under construction.
    std::unordered_map<int, int> vmap; // Brep vertex by VERTEX_POINT id.
    std::unordered_map<int, int> emap; // Brep edge by EDGE_CURVE id.
    std::vector<BRepRef> face_refs; // Face references in file order.
    std::map<int, std::tuple<int, int, double>> splits; // Edge split for a missing seam: its pieces and the normalized parameter of the cut.
    std::map<int, Surface> forms; // The file's analytic surface of a brep surface, over the window its face was read in.
    std::map<int, double> vertex_reach; // The farthest end of an edge's curve from a vertex, over an earlier read.
    std::map<int, double> held_tolerance; // Tolerance the faces read so far gave a vertex.
    std::vector<std::pair<int, double>> lacking; // Degenerated edge on a B-spline face: its vertex and the reach under which its gap is none.
public:
    std::map<int, double> reach; // The farthest end of an edge's curve from a vertex.
    std::map<int, double> line_gaps; // What OCCT's straight pcurve misses the curve of an EDGE_CURVE by.
    BRepBuilder(StepReader& reader, double precision, std::map<int, double> known = {}) : r(reader), tolerance(precision), vertex_reach(std::move(known)) {}
    bool reread() const;
    void attach_pcurve(int edge, int si, int c2, bool reversed_use);
    bool close_uv_gap_pair(const Surface& srf, int e1_idx, bool r1, NurbsCurve& c1, bool c1_at_start, int e2_idx, bool r2, NurbsCurve& c2, bool c2_at_start);
    void fix_intersecting_edges(int si, const BRepRef& er1, const BRepRef& er2, bool& current);
    void close_uv_gaps(int si, std::vector<std::vector<PendingEdge>>& loops);
    void finish_face(int si, bool reversed_face, std::vector<std::vector<PendingEdge>> loops);
    int get_vertex(int vp_id);
    std::optional<Point> cartesian_trim(const StepParam& selector);
    int trimmed_circle_quarter_count(const Axis2& axis, double radius, const Point& start, const Point& end) const;
    NurbsCurve trimmed_circle(const StepSubEntity& trim, const Point& start, const Point& end,
                              bool edge_sense);
    NurbsCurve trimmed_to(NurbsCurve c, const Point& vs, const Point& ve) const;
    NurbsCurve edge_curve(int curve_id, const Point& vs, const Point& ve, bool edge_sense, int depth = 0);
    int get_edge(int ec_id);
    NurbsCurve use_pcurve(int edge, bool reversed, const SupportView& srf, const Preimage& pre, const std::vector<Point>& seeds,
                          const NurbsCurve& file = NurbsCurve(), double file_error = INFINITY);
    std::vector<Point> use_st(const AnFace& an, const Loop& lp, int edge, bool reversed);
    static NurbsCurve seam_curve(const AnFace& an, double s, const Point& a, const Point& b, bool up = true);
    bool split_edge(int edge, double t);
    void split_at_poles(int edge, const AnFace& an);
    void split_at_angle(Loop& lp, const AnFace& an, double s);
    std::vector<int> pieces(int edge, bool reversed) const;
    void apply_splits();
    int bound_vertex(const std::vector<int>& bound_refs, const Point& p);
    void drop_split_edges(StepIds& ids);
    void join_seamless(std::vector<Loop>& loops, const AnFace& an, const std::vector<int>& bound_refs = {});
    void add_natural_bound(std::vector<Loop>& loops, const AnFace& an, const std::vector<int>& bound_refs);
    bool leaves_pole(const AnFace& an, const LoopEdge& le, double precision) const;
    std::vector<Loop> analytic_loops(const std::vector<int>& bound_refs, bool same_sense, const AnFace& an, double& precision);
    std::vector<PendingEdge> analytic_pending(const Loop& lp, const AnFace& an, const Window& w, const NurbsSurface& srf, double precision);
    void add_face_analytic(const std::vector<int>& bound_refs, bool same_sense, const AnFace& an);
    Point step_point_of(int vp_id);
    int topo_vertex_at(const std::vector<int>& vl_vertex_ids, const Point& q, double tol);
    NurbsSurface vertex_loop_surface(int surface_ref);
    std::vector<PendingEdge> pole_wire(
        const NurbsSurface& srf,
        const std::vector<Point>& grid,
        const std::vector<int>& vl_vertex_ids,
        double tol
    );
    std::vector<PendingEdge> seam_wire(
        const NurbsSurface& srf,
        const std::vector<Point>& grid,
        const std::vector<int>& vl_vertex_ids,
        double tol
    );
    bool add_face_vertex_loop(const std::vector<int>& vl_vertex_ids, int surface_ref, bool same_sense);
    std::vector<int> vertex_loop_ids(const std::vector<int>& bound_refs) const;
    static int forward_seam(const std::vector<NurbsCurve>& curves);
    static double nearest_parameter(const NurbsCurve& pc, const SupportView& support, const Point& p);
    static Point local_swept_uv(const Surface& s, const Point& p, const Point& guess, bool axial_p);
    NurbsCurve trim_loose_pcurve(const NurbsCurve& pc, const NurbsCurve& world, const SupportView& support, bool whole_loop, int edge) const;
    std::optional<NurbsCurve> source_pcurve(int edge, int geometry_id, int surface_id, const NurbsSurface& support, bool forward, bool seam, bool whole_loop, double& error);
    NurbsSurface seam_off_pcurves(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, const NurbsSurface& srf);
    void projected_loops(
        const std::vector<int>& bound_refs,
        const Proj& proj,
        const NurbsSurface& proj_srf,
        int surface_ref,
        bool same_sense,
        std::vector<Loop>& loops
    );
    double vertex_tolerance(int vertex) const;
    void hold(const PendingEdge& use, const SupportView& support);
    static bool at_pole(const NurbsSurface& s, const Point& p, double reach);
    double face_precision(const std::vector<Loop>& loops) const;
    std::vector<PendingEdge> projected_pending(const Loop& loop, const NurbsSurface& support, double precision);
    std::optional<NurbsCurve> swept_source_pcurve(int edge, int geometry_id, int surface_id, const Surface& support, double tau_u, double tau_v, double us, double vs, bool forward, bool seam, bool whole_loop, double& error);
    void join_seamless_swept(std::vector<Loop>& loops, const Surface& s);
    void add_face_swept(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, Surface s, double u_scale, double v_scale);
    void add_face_projected(const std::vector<int>& bound_refs, int surface_ref, bool same_sense);
    static Surface form_of(const AnFace& an, int su0, int nsu, double t0, double t1, int sv0, int nsv);
    std::optional<Curve> curve_of(int curve_id);
    void to_analytic(const StepIds& ids);
    void cone_through_bounds(const std::vector<int>& bound_refs, AnFace& an);
    void add_face(int face_id);
    void same_parameter(const std::vector<int>& bound_refs, int surface_ref, bool same_sense, const AnFace& an);
    BRep build_from_shell(int shell_id, const std::vector<int>& faces, StepIds& ids);
};

}
