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

// ═══════════════════════════════════════════════════════════════════════════
// Boxes and searches
// ═══════════════════════════════════════════════════════════════════════════
/// Return the box of a curve's control points.
Box curve_box(const NurbsCurve& c, double grow);

/// Return a box of a curve between two parameters.
Box curve_box(
    const Curve& c,
    double t0,
    double t1,
    double grow
);

/// Return the box of a surface's control points.
Box surface_box(const NurbsSurface& s, double grow);

/// Return a surface cut to a face's parameter box, a little wider, whole where it wraps.
NurbsSurface patch(const Surface& form, const Region& region);

/// Return whether a list holds an index.
bool holds_index(const std::vector<int>& list, int index);

/// Return whether a pave comes before another along their curve.
bool earlier(const Pave& a, const Pave& b);

/// A visitor of a box tree that gathers what it is shown.
struct Collect {
    std::vector<int>& hits; // Indices gathered so far.

    /// Gather an index.
    void operator()(int found) const {
        hits.push_back(found);
    }
};

/// Groups of indices joined pair by pair.
struct Groups {
    std::vector<int> parent; // Index each one hangs on, itself at a root.

    /// Start with every index on its own.
    explicit Groups(size_t count);

    /// Return the root of an index's group.
    int root(int v);

    /// Hang the group of one index on that of another.
    void join(int v, int onto);
};

// ═══════════════════════════════════════════════════════════════════════════
// Filler
// ═══════════════════════════════════════════════════════════════════════════
/// Finds where the vertices, edges and faces of two solids meet and cuts them there.
struct Filler {

    /// A vertex that stands for a common part of two shapes.
    struct Extent {
        int s1; // First shape, an edge.
        int s2; // Second shape, an edge or a face.
        int vertex; // Vertex that stands for the part.
        double reach; // Distance the part runs from the vertex.
        int kind; // 1 two edges, 2 an edge and a face, 3 a vertex there before such a crossing.
        std::vector<Point> ends{}; // Ends of a measured part on either side of the vertex.
    };

    /// A stretch of an edge that a section of its face with another face cut.
    struct CutStretch {
        int edge; // Edge that was cut.
        int face; // The other face of the section.
        double t0; // Start of the stretch on the edge.
        double t1; // End of the stretch on the edge.
    };

    /// A stretch of one edge that runs beside another.
    struct Stretch {
        double a; // Parameter of the first edge where they come nearest.
        double b; // Parameter of the second edge there.
        std::array<double, 2> part; // Range of the stretch on the first edge.
    };

    /// A section curve whose paves are being gathered.
    struct PendingSection {
        size_t curve = 0; // Index of the section curve.
        std::array<bool, 2>
            bound{}; // Whether its start and its end are vertices whatever meets there.
        const Point* origin = nullptr; // Start of a closed section, where it has one.
        std::vector<std::pair<int, int>> twins; // Pairs of vertices at one place of the section.
        bool crossing = false; // Whether the faces are known to pass through each other along it.
    };

    /// A pave at an end of a section.
    struct SectionBound {
        int curve = 0; // Index of the section curve.
        Pave pave{}; // The pave.
        bool shared_crossing = false; // Whether it lies where a bound both faces share is crossed.
    };

    DS& ds; // Data structure to fill.
    std::array<std::vector<int>, 2> act_v{}; // Used vertices of each operand.
    std::array<std::vector<int>, 2> act_e{}; // Used edges of each operand.
    std::array<std::vector<int>, 2> act_f{}; // Used faces of each operand, by local index.
    std::array<FlatBvh, 2> e_bvh{}; // Box tree over the edges of each operand.
    std::array<FlatBvh, 2> f_bvh{}; // Box tree over the faces of each operand.
    std::map<int, Curve> edge_forms{}; // Recognized curves of freeform edges.
    std::map<int, Surface> face_forms{}; // Recognized surfaces of freeform faces.
    std::map<std::pair<int, int>, std::vector<std::array<double, 2>>>
        lying{}; // Ranges of an edge common with another.
    std::vector<Extent> extents{}; // Vertices that stand for common parts.
    std::vector<std::pair<int, bool>>
        avoid_extension{}; // Vertices not to extend, and whether each grew to hold a crossing.
    std::vector<double> ef_held{}; // Vertex tolerances before the edges met the faces.
    std::vector<double> ff_held{}; // Vertex tolerances before the faces met.
    std::vector<std::pair<int, int>> micro{}; // Ends of section pieces too short to keep.
    int ef_start = 0; // First vertex made where an edge meets a face.
    std::vector<std::pair<int, double>>
        ef_spans{}; // Vertices of edge and face with the length each stands for.
    std::vector<CutStretch> cut_stretches{}; // Stretches of edges that sections cut.

    /// Return the tolerance of every vertex as it stands.
    std::vector<double> snapshot_tolerances() const;

    /// Return the held tolerance of a vertex, or a fallback for one made since.
    double held_tol(const std::vector<double>& held, int v, double fallback) const;

    /// Return the held tolerance of a vertex, or its own for one made since.
    double held_tol(const std::vector<double>& held, int v) const {
        return held_tol(held, v, tol(v));
    }

    /// Return the tolerance a vertex had before it grew.
    double held_tol(const std::map<int, double>& before, int v) const;

    /// Return whether an extent belongs to a vertex and to a pair of faces.
    bool extent_matches(
        const Extent& r,
        int rv,
        int ia,
        int ib,
        int mode
    ) const;

    /// Return whether a vertex must not be extended for a pair of faces.
    bool avoids_extension(int rv, bool grown_only) const;

    /// Return whether a vertex stands for a point of a section of two faces.
    bool extent_covers(
        int v,
        int ia,
        int ib,
        int mode,
        const Point& q,
        double ctol,
        double current_tol
    ) const;

    /// Return whether a point lies beside a common part of an edge, or its faces plainly cross.
    bool beside_part(
        const Extent& r,
        int ia,
        int ib,
        const Point& q,
        double held
    ) const;

    /// Return the unit normal of a face where it comes nearest to a point.
    Vector normal_near(int face, const Point& q) const;

    /// Return how far a vertex reaches along the common parts of two faces.
    double extended_reach(
        int v,
        int ia,
        int ib,
        int mode
    ) const;

    /// Return the line, circle or ellipse an edge is to rounding, else its curve.
    const Curve& form(int e);

    /// Return the elementary surface a face is to rounding, else its surface.
    const Surface& form(const Face& f, int id);

    /// Find where an edge meets a face by closed forms, false where none applies.
    bool closed_form_ef(
        int e,
        int fid,
        double tolerance,
        curve_surface_intersection::Result& r,
        bool& need_tolerant
    );

    /// Return the point of an edge nearest to a point.
    Point nearest(const Edge& e, const Point& p) const;

    /// Return the tolerance of a vertex.
    double tol(int v) const {
        return ds.vertices[ds.real(v)].tolerance;
    }

    /// Return the point of a vertex.
    const Point& at(int v) const {
        return ds.vertices[ds.real(v)].point;
    }

    /// Return how far an edge's curve runs off a face it bounds.
    static double deviation(const BRep& brep, const BRepRef& use, int face);

    /// Read both operands into the data structure.
    void init(const BRep& a, const BRep& b);

    /// Return the vertices of an operand after merging, each once.
    std::vector<int> real_vertices(int o) const;

    /// Return whether an edge has a pave at a vertex.
    bool has_pave(int e, int v) const;

    /// Add a pave at a vertex to an edge that has none there.
    void add_pave(int e, int v, double t);

    /// Grow a vertex to at least a tolerance.
    void grow(int v, double tolerance);

    /// Return the nearest candidate whose ball, grown by a tolerance, holds a point, -1 for none.
    int find_vertex(const std::vector<int>& candidates, const Point& p, double tolerance) const;

    /// Return the index of a face in the data structure.
    int index_of(const Face& f) const;

    /// Return the vertices of a face.
    std::vector<int> face_vertices(const Face& f) const;

    /// Return the vertices of an edge's paves.
    std::vector<int> edge_vertices(int e) const;

    /// Return the vertices of the paves of two edges.
    std::vector<int> pair_vertices(int ea, int eb) const;

    /// Return the step over which a crossing leaves the tolerance and a common part does not.
    static double probe(const Curve& c, const Edge& edge, double tolerance);

    /// Return how far an edge runs from one end by way of its middle to the other.
    static double extent(const Curve& c, const Edge& edge);

    /// Return the distance at which an edge counts as beside another.
    static double beside(const Edge& edge);

    /// Return the end on one side of the part about a parameter that stays within a tolerance.
    template <class Gap>
    static double part_end(
        const Curve& c,
        const Edge& edge,
        double t,
        double tolerance,
        const Gap& gap,
        bool at_last
    ) {

        double end;

        if (at_last)
            end = edge.t1;
        else
            end = edge.t0;

        double sign;

        if (at_last)
            sign = 1.0;
        else
            sign = -1.0;

        double in = 0.0;
        double out = sign * (edge.t1 - edge.t0) *
            std::min(20.0 * tolerance / std::max(extent(c, edge), 1e-300), 1.0);

        while (std::abs(out) < std::abs(end - t) && gap(c.point_at(t + out)) <= tolerance) {
            in = out;
            out *= 2.0;
        }

        if (std::abs(out) >= std::abs(end - t)) {
            out = end - t;

            if (gap(c.point_at(end)) <= tolerance)
                in = out;
        }

        for (int k = 0; k < 20 && in != out; ++k) {
            const double middle = 0.5 * (in + out);

            if (gap(c.point_at(t + middle)) <= tolerance)
                in = middle;
            else
                out = middle;
        }

        if (in == end - t)
            return end;

        return t + in;
    }

    /// Return the part of an edge about a parameter that stays within a tolerance of a gap.
    template <class Gap>
    static std::array<double, 2> common_part(
        const Curve& c,
        const Edge& edge,
        double t,
        double tolerance,
        const Gap& gap
    ) {

        const double first = part_end(
            c,
            edge,
            t,
            tolerance,
            gap,
            false
        );
        const double last = part_end(
            c,
            edge,
            t,
            tolerance,
            gap,
            true
        );

        return {first, last};
    }

    /// Return an edge's ends and the knots of its curve between them.
    static std::vector<double> spans(const Curve& c, const Edge& edge);

    /// Return whether a knot lies between two parameters and near neither.
    static bool parted(const std::vector<double>& knots, double a, double b);

    /// Return how far an edge's point is off a surface, less what it is off its own faces.
    double off_face(
        int e,
        const Surface& s,
        const Point& q,
        double tolerance
    ) const;

    /// Return the knots of a curve within a part, the middles between them and the part's end.
    static std::vector<double> places_within(const Curve& c, const std::array<double, 2>& part);

    /// Return the parts of a common part that stay within a tolerance at its knots.
    template <class Gap>
    static std::vector<std::array<double, 2>> unbroken(
        const Curve& c,
        const std::array<double, 2>& part,
        double tolerance,
        const Gap& gap
    ) {

        std::vector<std::array<double, 2>> pieces{part};
        double last = part[0];
        bool off = false;

        for (double t : places_within(c, part)) {
            if ((t < part[1] && gap(c.point_at(t)) > tolerance) != off) {
                double a = last;
                double b = t;

                for (int k = 0; k < 40; ++k) {
                    const double m = 0.5 * (a + b);

                    if ((gap(c.point_at(m)) > tolerance) == off)
                        a = m;
                    else
                        b = m;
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

    /// Return how far a common part runs from a parameter to its farther end.
    static double reach_of(const Curve& c, double t, const std::array<double, 2>& part);

    /// Return a box tree over the balls of vertices.
    FlatBvh vertex_tree(const std::vector<int>& vertices) const;

    /// Merge the vertices of two lists that touch and that a test lets be one.
    template <class Apart>
    void fuse(
        const std::vector<int>& first,
        const std::vector<int>& second,
        double fuzzy,
        const Apart& apart
    ) {

        Groups joined(ds.vertices.size());
        const FlatBvh tree = vertex_tree(second);
        std::vector<int> hits;

        for (int v : first) {
            Box vb;
            vb.add(at(v), tol(v));
            hits.clear();
            tree.query_box(
                vb.lo,
                vb.hi,
                fuzzy,
                Collect{hits}
            );
            std::sort(hits.begin(), hits.end());

            for (int w : hits)
                if (apart(v, w) && at(v).distance(at(w)) <= tol(v) + tol(w) + fuzzy)
                    joined.join(v, w);
        }

        merge_groups(first, second, joined);
    }

    /// Merge every group of more than one vertex.
    void merge_groups(
        const std::vector<int>& first,
        const std::vector<int>& second,
        Groups& joined
    );

    /// Merge the vertices of both operands that touch.
    void perform_vv();

    /// Put the vertices of each operand on the edges of the other they touch.
    void perform_ve();

    /// Return the paves of an edge in order.
    static std::vector<Pave> ordered(const Edge& e);

    /// Return whether most of a block lies on another.
    bool mostly_on(const PaveBlock& a, const PaveBlock& b, double tolerance) const;

    /// Return whether an edge at a parameter lies inside a part common with another edge.
    bool held(int e, int g, double t) const;

    /// Return ranges in order, those that touch as one.
    static std::vector<std::array<double, 2>> merged(std::vector<std::array<double, 2>> parts);

    /// Return whether both ends of a straight edge lie on the line of another.
    bool line_on_line(int ea, int eb, double tolerance);

    /// Find the part of a straight edge along another, false where there is none.
    bool line_part(
        int ea,
        int eb,
        double tolerance,
        std::array<double, 2>& part
    );

    /// Find a part of an edge along another, a quarter of it or more, false where there is none.
    bool coincident_part(
        int ea,
        int eb,
        double tolerance,
        std::array<double, 2>& part
    );

    /// Run an end of a common part on to the next vertex and return whether it may go on.
    bool carry_end(
        int ex,
        int ey,
        double tolerance,
        int side,
        std::array<double, 2>& part
    );

    /// Run a common part on to the next ends of either edge where they stay together.
    void carry_on(
        int ex,
        int ey,
        double tolerance,
        std::array<double, 2>& part
    );

    /// Find where the edges of both operands meet.
    void perform_ee();

    /// Find the stretches of an edge near another, false where it cannot be followed.
    bool follow(
        const Edge& a,
        const Edge& b,
        double tolerance,
        std::vector<Stretch>& stretches
    ) const;

    /// Find where two edges meet by closed forms, false where none applies.
    bool analytic_ee(
        int ea,
        int eb,
        double tolerance,
        curve_intersection::Result& r,
        bool& need_tolerant
    );

    /// Find where two arcs in one plane cross, false where they are not such arcs.
    bool circles(
        int ea,
        int eb,
        double tolerance,
        curve_intersection::Result& r,
        bool& need_tolerant
    );

    /// Return the rank of a kind of curve, higher for a more general one.
    static int curve_type_rank(Curve::Kind k);

    /// Return the angle a curve turns through between two parameters.
    static double curve_deflection(const Curve& c, double t0, double t1);

    /// Return how far the common part of a crossing runs along either edge, by boxes in boxes.
    double ee_box_reach(
        const Edge& a,
        const Curve& ca,
        double ta,
        const Edge& b,
        const Curve& cb,
        double tb,
        const Point& p0,
        double reach0
    ) const;

    /// Return whether two edges already made a vertex where they cross.
    bool crossed_at(int ea, int eb, int v) const;

    /// Return whether two edges are straight and neither lies on the line of the other.
    bool skew_lines(int ea, int eb, double tolerance);

    /// Make a vertex where two edges meet, unless they meet inside a common part.
    void ee_point(
        int ea,
        int eb,
        double ta,
        double tb
    );

    /// Put a vertex on two edges at a place, unless a pave of both already holds it.
    template <class Holds>
    void ee_vertex(
        int ea,
        int eb,
        double ta,
        double tb,
        double reach,
        const Holds& holds
    );

    /// Find where two edges come within a tolerance without crossing.
    void tolerant_ee(
        int ea,
        int eb,
        double tolerance,
        const std::array<double, 2>* shared = nullptr
    );

    /// Put the vertices of each operand on the faces of the other they touch.
    void perform_vf();

    /// Return the vertex of an edge and a face that holds a point, -1 for none.
    int vertex_at(
        int e,
        const Face& f,
        const Point& p,
        double tolerance
    );

    /// Return the parts of an edge that lie on a face.
    std::vector<std::array<double, 2>> on_parts(int e, int fid, double tolerance) const;

    /// Find where an edge that runs beside a surface meets it, false where it cannot be followed.
    bool follow(
        const Edge& edge,
        const Surface& s,
        double tolerance,
        std::vector<curve_surface_intersection::Hit>& hits
    ) const;

    /// Find where the edges of each operand meet the faces of the other.
    void perform_ef();

    /// Merge the vertices the edges and faces made that touch.
    void treat_ef_vertices();

    /// Make a vertex where an edge meets a face.
    void ef_point(
        int e,
        int fid,
        double t,
        Point uv,
        double nearness
    );

    /// Find where an edge comes within a tolerance of a face without crossing it.
    template <class Held>
    void tolerant_ef(
        int e,
        int fid,
        double tolerance,
        const curve_surface_intersection::Result& exact,
        const Held& held
    );

    /// Cut the edges into blocks at their paves.
    void make_blocks();

    /// Merge the paves of an edge that touch and return those left.
    std::vector<Pave> settled_paves(const Edge& edge);

    /// Return the vertices of a block in order of their indices.
    std::pair<int, int> key(const PaveBlock& b) const;

    /// Return the distance of a point off a block, 1e300 beyond a limit.
    double off_block(const PaveBlock& b, const Point& p, double within = 1e300) const;

    /// Return whether a point lies on a block.
    bool on_block(const PaveBlock& b, const Point& p, double tolerance) const;

    /// Return whether two blocks between the same vertices lie on one another.
    bool coincide(const PaveBlock& a, const PaveBlock& b, double tolerance) const;

    /// Make two blocks one common block.
    void join(int a, int b);

    /// Return whether two blocks run alike at a place of the first.
    bool alike(const PaveBlock& a, const PaveBlock& b, double s = 0.5) const;

    /// Return the tolerance two blocks between the same vertices may part by besides their own.
    double slack(const PaveBlock& a, const PaveBlock& b) const;

    /// Make common blocks of the edges that lie on each other.
    void make_commons();

    /// Return whether a block bounds a face.
    bool face_bounded(const Face& f, int b) const;

    /// Return whether a block lies on a face or bounds it.
    bool face_has(const Face& f, int b) const;

    /// Return the blocks on a face and on its bounds.
    std::vector<int> face_blocks(const Face& f) const;

    /// Return whether a surface is a plane or linear both ways.
    static bool flat(const Surface& s);

    /// Return whether a block lies on a face and inside its bounds.
    bool coincident_on_face(
        const PaveBlock& block,
        const Curve& c,
        double btol,
        const Face& f,
        bool flat,
        bool strict_interior
    ) const;

    /// Return whether a block runs in both faces of a section.
    bool runs_in_faces(int b, const Section& c) const;

    /// Put the blocks of each operand in the faces of the other they lie in.
    void make_in_blocks();

    /// Give common blocks and the vertices at their ends the tolerance that covers all of them.
    void common_tolerances();

    /// Cut a block and those common with it at a vertex along them.
    void split_block(int b, int v);

    /// Cut one block of an edge at a vertex and return the new piece.
    int split_one(int k, int v);

    /// Find where the faces of both operands meet.
    void perform_ff();

    /// Take two section pieces that meet at a joint as one block they run along.
    void join_pieces(int ia, int ib, size_t first);

    /// Return whether a vertex lies by a pave of the sections from an index on.
    bool beside_pave(size_t first, int v) const;

    /// Return the vertices both faces hold, in order.
    std::vector<int> shared_vertices(int ia, int ib) const;

    /// Return the vertices both faces hold that lie on no section of theirs.
    std::vector<int> missed_sections(int ia, int ib, size_t first);

    /// Find where a block on a shared surface crosses the bound of a face, false where it does not.
    bool find_bound_crossing(
        const Face& f,
        const Surface& s,
        const Surface& own,
        const Curve& c,
        double edge_tolerance,
        const PaveBlock& block,
        Point& crossing
    ) const;

    /// Cut a block on a shared surface where it crosses the bound of a face.
    void cut_at_bound(
        int target,
        int source,
        int e,
        int b
    );

    /// Put the blocks of a face in another face on the same surface they lie in.
    void same_domain_in_blocks(int target, int source);

    /// Return for each section piece the first piece of its closed chain, -1 in an open one.
    std::vector<int> loops(const std::vector<bop_ff::Curve>& curves) const;

    /// Find where a circle or ellipse cut by a plane starts, false for another closed chain.
    bool loop_origin(
        int ia,
        int ib,
        const std::vector<bop_ff::Curve>& curves,
        const std::vector<int>& loop,
        int chain,
        Point& origin
    ) const;

    /// Find where a walk starts a closed section of a freeform face, false for none.
    bool walk_start(
        int ia,
        int ib,
        const std::vector<const bop_ff::Curve*>& on,
        Point& start
    ) const;

    /// Return whether a closed chain crosses a seam of either face.
    bool crosses_seam(
        int ia,
        int ib,
        const std::vector<bop_ff::Curve>& curves,
        const std::vector<int>& loop,
        int chain
    ) const;

    /// Return the vertices of some bounds of sections, none twice in a row.
    static std::vector<int> bound_vertices(
        const std::vector<SectionBound>& bounds,
        size_t from,
        size_t to
    );

    /// Return the vertices a section of two faces may pass, and those of each face.
    std::vector<int> section_candidates(
        int ia,
        int ib,
        const std::vector<int>* ef,
        std::array<std::vector<int>, 2>& both
    ) const;

    /// Return the parameter step of a curve over a distance.
    static double resolution(const Curve& w, double distance);

    /// Put the vertices of both faces on a section.
    void put_curve_paves(
        PendingSection& ps,
        const std::vector<int>& candidates,
        const std::array<std::vector<int>, 2>& both,
        const std::vector<int>* ef,
        std::map<int, double>& before
    );

    /// Record a section of two faces and gather its paves.
    PendingSection prepare_section(
        int ia,
        int ib,
        const bop_ff::Curve& section,
        const Point* origin,
        const std::vector<int>& candidates,
        const std::array<std::vector<int>, 2>& both,
        const std::vector<int>* ef,
        std::map<int, double>& before
    );

    /// Drop paves of sections that only a grown vertex reaches.
    void filter_paves_on_curves(
        std::vector<PendingSection>& pending,
        const std::map<int, double>& before
    );

    /// Remember a vertex's tolerance and grow it.
    void save_and_grow(std::map<int, double>& before, int v, double d);

    /// Return whether a section leaves the ball of a vertex.
    bool section_leaves_vertex(const Curve& w, int v, double held) const;

    /// Return whether a parameter of a section lies by one of its paves.
    bool section_near_pave(const Section& c, double t) const;

    /// Return whether a section at a parameter lies on a bound of a face.
    bool section_on_bound(
        const Section& c,
        double t,
        int side,
        bool widened_only
    ) const;

    /// Return whether a section has a crease at a parameter.
    bool section_crease(const Section& c, double s) const;

    /// Return whether a stretch of a section lies inside both faces.
    bool section_inside(
        const Section& s,
        int ia,
        int ib,
        double t,
        double next
    ) const;

    /// Put the vertices on a section that its ends stick to.
    void put_stick_paves(
        Section& c,
        const std::vector<int>& candidates,
        std::map<int, double>& before
    );

    /// Put the vertices of edges and faces on a section.
    void put_ef_paves(
        PendingSection& ps,
        const std::vector<int>* ef,
        bool put_ef,
        std::map<int, double>& before
    );

    /// Put the pave that closes a closed section.
    void put_closing_pave(Section& c, bool closed, std::map<int, double>& before);

    /// Return whether a bound covers a section from a parameter to a pave.
    bool bound_covered_to_pave(const Section& c, double t) const;

    /// Return whether a shared bound runs apart from the edge of a face it is one with.
    bool twins_apart(int block, int face) const;

    /// Cut a section where it crosses a bound that both faces share.
    void cut_shared_bounds(Section& c, bool crossing, std::set<int>& shared_crossings);

    /// Put vertices at the ends of a section.
    void put_bound_paves(PendingSection& ps, bool closed, std::vector<SectionBound>& bounds);

    /// Put the last paves on a section and order them.
    void end_section(
        PendingSection& ps,
        const std::vector<int>& candidates,
        const std::vector<int>* ef,
        bool put_ef,
        std::map<int, double>& before,
        std::vector<SectionBound>& bounds
    );

    /// Return the piece of a section before one of its paves.
    PaveBlock section_piece(size_t curve, size_t i) const;

    /// Return whether the vertices at the ends of a stretch cover all of it.
    bool span_covered(
        const Curve& w,
        double held,
        double t1,
        int v1,
        double t2,
        int v2
    ) const;

    /// Return whether the vertices at the ends of a piece cover all of it.
    bool covered(const PaveBlock& piece) const;

    /// Return whether two points of a section are one.
    bool one(const Section& c, const Point& p, const Point& q) const;

    /// Return whether a piece of a section lies in both faces.
    bool in_faces(const PaveBlock& piece) const;

    /// Return the block of either face a piece lies on, -1 for none.
    int existing_block(const PaveBlock& block, bool bounds) const;

    /// Add the vertices at the ends of a section's pieces that no block of the faces has.
    void new_ends(size_t curve, std::set<int>& ends) const;

    /// Cut the blocks of two faces at the ends of their sections.
    void cut_blocks(
        int ia,
        int ib,
        const std::set<int>& ends,
        const std::vector<SectionBound>& bounds
    );

    /// Make blocks of the pieces of a section.
    void block_section(
        const PendingSection& ps,
        std::map<int, double>& before,
        const std::set<int>& ends,
        const std::vector<SectionBound>& bounds
    );

    /// Put the paves on the sections of a pair of faces, those each made on the others too.
    void pave_sections(
        std::vector<PendingSection>& pending,
        const std::vector<int>& candidates,
        const std::vector<int>* ef,
        bool allow_put_ef,
        std::map<int, double>& before,
        std::vector<SectionBound>& bounds,
        std::set<int>& ends
    );

    /// Make sections of the curves two faces meet in.
    void make_sections(
        int ia,
        int ib,
        std::vector<bop_ff::Curve>& curves,
        const std::vector<const Point*>& origins,
        const std::vector<int>* ef,
        bool allow_put_ef,
        bool crossing = false
    );

    /// Return the section blocks that lie on some face.
    std::vector<int> active_sections() const;

    /// Return the box of a section block.
    Box section_box(int s) const;

    /// Cut a section block at a vertex and return the new piece.
    int split_section_block(int s, int v, double t);

    /// Merge the vertices at the ends of sections that touch.
    void fuse_section_ends();

    /// Cut section blocks at vertices given for each.
    void apply_section_cuts(std::map<int, std::vector<std::pair<double, int>>>& cuts);

    /// Cut section blocks where they cross one another or an edge block lying in their faces.
    void intersect_section_blocks();

    /// Split the blocks of edges at vertices made where sections cross them.
    void cut_edge_blocks(const std::vector<std::pair<int, int>>& cuts);

    /// Cut section blocks where another ends on them.
    void split_section_t_junctions();

    /// Make one block of the section blocks that lie on one another.
    void unify_coincident_sections();

    /// Intersect and merge the section blocks of all pairs of faces.
    void post_treat_ff();

    /// Return whether a block lies on all of some faces.
    bool lies_on_all(int b, const std::vector<int>& faces, double tolerance) const;

    /// Make section blocks common with the blocks of edges they lie on.
    void force_sections();

    /// Return whether a block runs inside a face.
    bool runs_inside(const PaveBlock& block, const Face& face) const;

    /// Make common the pieces sections cut off edges of both operands that lie on each other.
    void join_cut_blocks();

    /// Put the stretches of edges that sections cut in the faces they run in.
    void put_cut_blocks_in_faces();

    /// Put section blocks and edges in other faces they lie in.
    void put_se_in_other_faces();

    /// Bring vertices back to the tolerance their blocks need.
    void correct_tolerances(const std::vector<double>& held);

    /// Give blocks their merged vertices and drop those that collapsed.
    void update_pave_blocks();

    /// Cut degenerated edges where blocks of their faces arrive.
    void process_de();

    /// Move the ends of blocks along their curves to the points of their vertices.
    void refine_block_ranges();
};

}
