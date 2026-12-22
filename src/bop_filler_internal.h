#pragma once

#include "bop_ds.h"
#include "bop_ff.h"
#include "curve_intersection.h"
#include "curve_surface_intersection.h"
#include "flat_bvh.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

namespace laika_cpp::bop::detail {

inline constexpr double confusion = 1e-7;

Box curve_box(const NurbsCurve& c, double grow);
Box curve_box(const Curve& c, double t0, double t1, double grow);
Box surface_box(const NurbsSurface& s, double grow);
NurbsSurface patch(const Surface& form, const Region& region);

struct Filler {
    DS& ds;
    std::array<std::vector<int>, 2> act_v{}, act_e{}, act_f{};
    std::array<FlatBvh, 2> e_bvh{}, f_bvh{};
    std::map<int, Curve> edge_forms{};
    std::map<int, Surface> face_forms{};
    std::map<std::pair<int, int>, std::vector<std::array<double, 2>>> lying{}; // (edge, edge of the other operand) -> the pave blocks of the first, as ranges, that EE made common with blocks of the second
    struct Extent {
        int s1, s2, vertex;
        double reach;
        int kind; // 1 a vertex of two edges, 2 one of an edge and a face, 3 one that was there where an edge crosses a face
        std::vector<Point> ends{}; // where a measured common part ends on either side of the vertex
    };
    std::vector<Extent> extents{};
    std::vector<std::pair<int, bool>> avoid_extension{}; // a vertex, and whether it grew to hold the crossing
    std::vector<double> ef_held{};
    std::vector<double> ff_held{};
    std::vector<std::pair<int, int>> micro{};
    int ef_start = 0;
    std::vector<std::pair<int, double>> ef_spans{};

    /// A stretch of an edge that a section of its face with another face cut.
    struct CutStretch {
        int edge; // Edge that was cut.
        int face; // The other face of the section.
        double t0; // Start of the stretch on the edge.
        double t1; // End of the stretch on the edge.
    };

    std::vector<CutStretch> cut_stretches{};
    std::vector<double> snapshot_tolerances() const;
    double held_tol(const std::vector<double>& held, int v, double fallback) const;
    double held_tol(const std::vector<double>& held, int v) const { return held_tol(held, v, tol(v)); }
    double held_tol(const std::map<int, double>& before, int v) const;
    bool extent_matches(const Extent& r, int rv, int ia, int ib, int mode) const;
    bool extent_covers(int v, int ia, int ib, int mode, const Point& q, double ctol, double current_tol) const;
    double extended_reach(int v, int ia, int ib, int mode) const;
    const Curve& form(int e);
    const Surface& form(const Face& f, int id);
    bool closed_form_ef(int e, int fid, double tolerance, curve_surface_intersection::Result& r, bool& need_tolerant);
    Point nearest(const Edge& e, const Point& p) const { return ds.curve_of(e).point_at(parameter(ds.curve_of(e), p, e.t0, e.t1)); }
    double tol(int v) const { return ds.vertices[ds.real(v)].tolerance; }
    const Point& at(int v) const { return ds.vertices[ds.real(v)].point; }
    static double deviation(const BRep& brep, const BRepRef& use, int face);
    void init(const BRep& a, const BRep& b);
    std::vector<int> real_vertices(int o) const;
    bool has_pave(int e, int v) const;
    void add_pave(int e, int v, double t);
    void grow(int v, double tolerance);
    int find_vertex(const std::vector<int>& candidates, const Point& p, double tolerance) const;
    std::vector<int> face_vertices(const Face& f) const { return ds.face_vertices(static_cast<int>(&f - ds.faces.data())); }
    std::vector<int> edge_vertices(int e) const;
    static double probe(const Curve& c, const Edge& edge, double tolerance);
    static double extent(const Curve& c, const Edge& edge);
    static double beside(const Edge& edge) { return Point(edge.box.lo[0], edge.box.lo[1], edge.box.lo[2]).distance(Point(edge.box.hi[0], edge.box.hi[1], edge.box.hi[2])) / 200000.0; }

    template <class Gap> static std::array<double, 2> common_part(const Curve& c, const Edge& edge, double t, double tolerance, const Gap& gap) {
        std::array<double, 2> part{t, t};
        for (int side = 0; side < 2; ++side) {
            const double end = side ? edge.t1 : edge.t0;
            double in = 0.0, out = (side ? 1.0 : -1.0) * (edge.t1 - edge.t0) * std::min(20.0 * tolerance / std::max(extent(c, edge), 1e-300), 1.0);
            while (std::abs(out) < std::abs(end - t) && gap(c.point_at(t + out)) <= tolerance)
                in = out, out *= 2.0;
            if (std::abs(out) >= std::abs(end - t)) {
                out = end - t;
                if (gap(c.point_at(end)) <= tolerance)
                    in = out;
            }
            for (int k = 0; k < 20 && in != out; ++k)
                (gap(c.point_at(t + 0.5 * (in + out))) <= tolerance ? in : out) = 0.5 * (in + out);
            part[side] = t + in;

            if (in == end - t)
                part[side] = end;
        }
        return part;
    }
    static std::vector<double> spans(const Curve& c, const Edge& edge);
    static bool parted(const std::vector<double>& knots, double a, double b);
    double off_face(int e, const Surface& s, const Point& q, double tolerance) const;

    template <class Gap> static std::vector<std::array<double, 2>> unbroken(const Curve& c, const std::array<double, 2>& part, double tolerance, const Gap& gap) {
        std::vector<std::array<double, 2>> pieces{part};
        std::vector<double> places;
        if (c.kind() == Curve::Kind::Nurbs) {
            const std::vector<double> knots = c.nurbs().get_span_vector();
            for (size_t k = 0; k + 1 < knots.size(); ++k)
                for (const double t : {knots[k], 0.5 * (knots[k] + knots[k + 1])})
                    if (t > part[0] && t < part[1])
                        places.push_back(t);
        }
        places.push_back(part[1]);
        double last = part[0];
        bool off = false;
        for (double t : places) {
            if ((t < part[1] && gap(c.point_at(t)) > tolerance) != off) {
                double a = last, b = t;
                for (int k = 0; k < 40; ++k) {
                    const double m = 0.5 * (a + b);
                    ((gap(c.point_at(m)) > tolerance) == off ? a : b) = m;
                }
                if (off)
                    pieces.push_back({b, part[1]});
                else
                    pieces.back()[1] = a;
                off = !off;
            }
            last = t;
        }
        return pieces;
    }
    static double reach_of(const Curve& c, double t, const std::array<double, 2>& part);

    template <class Apart> void fuse(const std::vector<int>& first, const std::vector<int>& second, double fuzzy, const Apart& apart) {
        std::vector<int> parent(ds.vertices.size());
        std::iota(parent.begin(), parent.end(), 0);
        const auto root = [&](int v) {
            while (parent[v] != v)
                v = parent[v] = parent[parent[v]];
            return v;
        };
        std::vector<FlatBvh::Item> v_items;
        v_items.reserve(second.size());
        for (int w : second) {
            Box wb;
            wb.add(at(w), tol(w));
            v_items.push_back({wb.lo, wb.hi, w});
        }
        FlatBvh v1_bvh;
        v1_bvh.build(std::move(v_items));
        std::vector<int> hits;
        for (int v : first) {
            Box vb;
            vb.add(at(v), tol(v));
            hits.clear();
            v1_bvh.query_box(vb.lo, vb.hi, fuzzy, [&](int w) { hits.push_back(w); });
            std::sort(hits.begin(), hits.end());
            for (int w : hits)
                if (apart(v, w) && at(v).distance(at(w)) <= tol(v) + tol(w) + fuzzy)
                    parent[root(v)] = root(w);
        }
        std::map<int, std::vector<int>> groups;
        for (const std::vector<int>* list : {&first, &second})
            for (int v : *list)
                groups[root(v)].push_back(v);
        for (const auto& [unused, group] : groups)
            if (group.size() > 1)
                ds.merge(group);
    }
    void perform_vv();
    void perform_ve();
    static std::vector<Pave> ordered(const Edge& e);
    bool mostly_on(const PaveBlock& a, const PaveBlock& b, double tolerance) const;
    bool held(int e, int g, double t) const;
    static std::vector<std::array<double, 2>> merged(std::vector<std::array<double, 2>> parts);
    bool line_on_line(int ea, int eb, double tolerance);
    bool coincident_part(int ea, int eb, double tolerance, std::array<double, 2>& part);
    void carry_on(int ex, int ey, double tolerance, std::array<double, 2>& part);
    void perform_ee();
    struct Stretch {
        double a, b;
        std::array<double, 2> part;
    };
    bool follow(const Edge& a, const Edge& b, double tolerance, std::vector<Stretch>& stretches) const;
    bool analytic_ee(int ea, int eb, double tolerance, curve_intersection::Result& r, bool& need_tolerant);
    bool circles(int ea, int eb, double tolerance, curve_intersection::Result& r, bool& need_tolerant);
    static int curve_type_rank(Curve::Kind k);
    static double curve_deflection(const Curve& c, double t0, double t1);
    double ee_box_reach(const Edge& a, const Curve& ca, double ta, const Edge& b, const Curve& cb, double tb, const Point& p0, double reach0) const;
    void ee_point(int ea, int eb, double ta, double tb);
    template <class Holds> void ee_vertex(int ea, int eb, double ta, double tb, double reach, const Holds& holds);
    void tolerant_ee(int ea, int eb, double tolerance, const std::array<double, 2>* shared = nullptr);
    void perform_vf();
    int vertex_at(int e, const Face& f, const Point& p, double tolerance);
    std::vector<std::array<double, 2>> on_parts(int e, int fid, double tolerance) const;
    bool follow(const Edge& edge, const Surface& s, double tolerance, std::vector<curve_surface_intersection::Hit>& hits) const;
    void perform_ef();
    void treat_ef_vertices();
    void ef_point(int e, int fid, double t, Point uv, double nearness);
    template <class Held> void tolerant_ef(int e, int fid, double tolerance, const curve_surface_intersection::Result& exact, const Held& held);
    void make_blocks();
    std::pair<int, int> key(const PaveBlock& b) const { return ds.block_key(b); }
    double off_block(const PaveBlock& b, const Point& p, double within = 1e300) const { return ds.off_block(b, p, within); }
    bool on_block(const PaveBlock& b, const Point& p, double tolerance) const { return off_block(b, p, tolerance) <= tolerance; }
    bool coincide(const PaveBlock& a, const PaveBlock& b, double tolerance) const;
    void join(int a, int b);
    bool alike(const PaveBlock& a, const PaveBlock& b, double s = 0.5) const;
    double slack(const PaveBlock& a, const PaveBlock& b) const;
    void make_commons();
    bool face_bounded(const Face& f, int b) const { return ds.face_bounded(static_cast<int>(&f - ds.faces.data()), b); }
    bool face_has(const Face& f, int b) const { return ds.face_has(static_cast<int>(&f - ds.faces.data()), b); }
    std::vector<int> face_blocks(const Face& f) const { return ds.face_blocks(static_cast<int>(&f - ds.faces.data())); }

    /// A plane, or a NURBS surface linear both ways
    static bool flat(const Surface& s) {
        return s.kind() == Surface::Kind::Plane || (s.kind() == Surface::Kind::Nurbs && s.nurbs().degree(0) == 1 && s.nurbs().degree(1) == 1);
    }

    bool coincident_on_face(const PaveBlock& block, const Curve& c, double btol, const Face& f, bool flat, bool strict_interior) const;
    bool runs_in_faces(int b, const Section& c) const;
    void make_in_blocks();
    void common_tolerances();
    void split_block(int b, int v);
    void perform_ff();
    void join_pieces(int ia, int ib, size_t first);
    bool beside_pave(size_t first, int v) const;
    std::vector<int> missed_sections(int ia, int ib, size_t first);
    int same_domain_state(
        const Face& target,
        const Surface& target_surface,
        const Surface& source_surface,
        const Point& point,
        double edge_tolerance
    ) const;
    bool find_bound_crossing(
        const Face& f,
        const Surface& s,
        const Surface& own,
        const Curve& c,
        double edge_tolerance,
        const PaveBlock& block,
        Point& crossing
    ) const;
    void cut_at_bound(
        int target,
        int source,
        int e,
        int b
    );
    void same_domain_in_blocks(int target, int source);
    std::vector<int> loops(const std::vector<bop_ff::Curve>& curves) const;
    bool loop_origin(int ia, int ib, const std::vector<bop_ff::Curve>& curves, const std::vector<int>& loop, int chain, Point& origin) const;
    bool walk_start(int ia, int ib, const std::vector<const bop_ff::Curve*>& on, Point& start) const;
    bool crosses_seam(int ia, int ib, const std::vector<bop_ff::Curve>& curves, const std::vector<int>& loop, int chain) const;
    struct PendingSection {
        size_t curve = 0;
        std::array<bool, 2> bound{};
        const Point* origin = nullptr;
        std::vector<std::pair<int, int>> twins;
    };
    struct SectionBound {
        int curve = 0;
        Pave pave{};
        bool shared_crossing = false;
    };
    static std::vector<int> bound_vertices(const std::vector<SectionBound>& bounds, size_t from, size_t to);
    std::vector<int> section_candidates(int ia, int ib, const std::vector<int>* ef, std::array<std::vector<int>, 2>& both) const;
    static double resolution(const Curve& w, double distance);
    void put_curve_paves(PendingSection& ps, int ia, int ib, const std::vector<int>& candidates, const std::array<std::vector<int>, 2>& both,
                         const std::vector<int>* ef, std::map<int, double>& before);
    PendingSection prepare_section(int ia, int ib, const bop_ff::Curve& section, const Point* origin, const std::vector<int>& candidates,
                                   const std::array<std::vector<int>, 2>& both, const std::vector<int>* ef, std::map<int, double>& before);
    void filter_paves_on_curves(std::vector<PendingSection>& pending, const std::map<int, double>& before);
    void save_and_grow(std::map<int, double>& before, int v, double d);
    bool section_leaves_vertex(const Curve& w, int v, double held) const;
    bool section_near_pave(const Section& c, double t) const;
    bool section_on_bound(const Section& c, double t, int side, bool widened_only) const;
    bool section_crease(const Section& c, double s) const;
    bool section_inside(const Section& s, int ia, int ib, double t, double next) const;
    void put_stick_paves(Section& c, const std::vector<int>& candidates, std::map<int, double>& before);
    void put_ef_paves(PendingSection& ps, const std::vector<int>* ef, bool put_ef, std::map<int, double>& before);
    void put_closing_pave(Section& c, bool closed, std::map<int, double>& before);
    bool bound_covered_to_pave(const Section& c, double t) const;
    void cut_shared_bounds(Section& c, std::set<int>& shared_crossings);
    void put_bound_paves(PendingSection& ps, bool closed, std::vector<SectionBound>& bounds);
    void end_section(PendingSection& ps, const std::vector<int>& candidates, const std::vector<int>* ef, bool put_ef, std::map<int, double>& before, std::vector<SectionBound>& bounds);
    PaveBlock section_piece(size_t curve, size_t i) const;
    bool span_covered(const Curve& w, double held, double t1, int v1, double t2, int v2) const;
    bool covered(const PaveBlock& piece) const;
    bool one(const Section& c, const Point& p, const Point& q) const;
    bool in_faces(const PaveBlock& piece) const;
    int existing_block(const PaveBlock& block, bool bounds) const;
    void new_ends(size_t curve, std::set<int>& ends) const;
    void cut_blocks(int ia, int ib, const std::set<int>& ends, const std::vector<SectionBound>& bounds);
    void block_section(const PendingSection& ps, std::map<int, double>& before, const std::set<int>& ends, const std::vector<SectionBound>& bounds);
    void make_sections(int ia, int ib, std::vector<bop_ff::Curve>& curves, const std::vector<const Point*>& origins, const std::vector<int>* ef, bool allow_put_ef);
    std::vector<int> active_sections() const;
    Box section_box(int s) const;
    int split_section_block(int s, int v, double t);
    void fuse_section_ends();
    void apply_section_cuts(std::map<int, std::vector<std::pair<double, int>>>& cuts);
    void intersect_section_blocks();
    void split_section_t_junctions();
    void unify_coincident_sections();
    void post_treat_ff();
    bool lies_on_all(int b, const std::vector<int>& faces, double tolerance) const;
    void force_sections();
    bool runs_inside(const PaveBlock& block, const Face& face) const;
    void put_cut_blocks_in_faces();
    void put_se_in_other_faces();
    void correct_tolerances(const std::vector<double>& held);
    void update_pave_blocks();
    void process_de();
    void refine_block_ranges();
};

}
