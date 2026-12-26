#pragma once

#include "brep.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace laika_cpp::bop {

// ═══════════════════════════════════════════════════════════════════════════
// Bounding box and UV region
// ═══════════════════════════════════════════════════════════════════════════

/// Axis-aligned 3D bounding box grown by a tolerance.
struct Box {
    std::array<double, 3> lo{1e300, 1e300, 1e300}; // Lower corner coordinates.
    std::array<double, 3> hi{-1e300, -1e300, -1e300}; // Upper corner coordinates.

    /// Expand box to contain point p with optional padding.
    void add(const Point& p, double grow = 0.0);

    /// Return true when this box overlaps other within gap.
    bool overlaps(const Box& other, double gap = 0.0) const;
};

/// Sampled face boundary loops in surface UV parameters for point classification.
struct Region {

    /// Sampled pcurve segment with conservative chord deviation bound.
    struct Arc {
        const Curve* curve = nullptr; // Underlying 2D pcurve.
        double t0 = 0.0; // Segment start parameter.
        double t1 = 0.0; // Segment end parameter.
        double bulge = 0.0; // Maximum chord deviation bound.
        std::array<double, 2> turn{0.0, 0.0}; // Whole-period UV shift applied to segment.
    };

    /// Bounding box and maximum bulge over a block of 16 consecutive segments.
    struct Stretch {
        std::array<double, 2> lo{1e300, 1e300}; // Lower UV corner of 16-segment run.
        std::array<double, 2> hi{-1e300, -1e300}; // Upper UV corner of 16-segment run.
        double bulge = 0.0; // Largest segment bulge in run.
    };

    std::vector<std::vector<xyz>> loops; // Sampled UV polylines per wire.
    std::vector<std::vector<Arc>> arcs; // Optional exact pcurve segments per loop.
    std::vector<std::vector<Stretch>> stretches; // Grouped 16-segment bounds per loop.
    std::vector<int> winds; // Periodic winding axis per loop, or -1 if closed.
    double eps = 1e-9; // UV distance counted as lying on boundary.
    std::array<double, 2> period{0.0, 0.0}; // Surface period per UV axis, or zero.
    bool whole = false; // True when analytic parameters extend across periods.
    std::array<double, 2> lo{1e300, 1e300}; // Lower UV bound of sampled vertices.
    std::array<double, 2> hi{-1e300, -1e300}; // Upper UV bound of sampled vertices.
    double bulge = 0.0; // Maximum pcurve bulge across all loops.

    /// Append a sampled UV loop with winding axis and pcurve segments.
    void add_loop(std::vector<xyz> loop, int winding = -1, std::vector<Arc> pieces = {});

    /// Return periodic axis wrapped once between endpoints, or -1 if closed.
    int winding(const xyz& from, const xyz& to) const;

    /// Return periodic winding axis of open band loops, or -1 if all close.
    int band() const;

    /// Classify UV point as 1 inside, 0 on boundary, or -1 outside.
    int state(const xyz& uv) const {
        return state(
            uv,
            1.0,
            1.0,
            eps
        );
    }

    /// Classify UV point with distances scaled by surface speeds su and sv.
    int state(
        const xyz& uv,
        double su,
        double sv,
        double tolerance
    ) const;

    /// Return signed 2D polygon area of the sampled UV loops.
    double area() const;

    /// Find an interior UV point and optional spread of scanline interior points.
    bool interior(Point& uv, std::vector<Point>* spread = nullptr) const;
};

/// Return UV repetition periods of a NURBS surface, or zero per non-periodic axis.
std::array<double, 2> surface_period(const NurbsSurface& s);

/// Return UV repetition periods of an analytic or NURBS surface.
std::array<double, 2> surface_period(const Surface& s);

/// Return true when two UV loop endpoints coincide within rounding tolerance.
bool met(const xyz& p, const xyz& q);

/// Append shifted pcurve samples and segment arcs over [t0, t1] to loop.
void sample(
    const Curve& curve,
    double t0,
    double t1,
    const std::array<double, 2>& turn,
    std::vector<xyz>& loop,
    std::vector<Region::Arc>& pieces
);

/// Shift hole loop by whole periods nearest outer loop center and return shift.
std::array<double, 2> join_turn(
    const std::vector<xyz>& outer,
    const std::array<double, 2>& period,
    std::vector<xyz>& hole,
    std::vector<Region::Arc>& pieces
);

/// Build UV classification region for a BRep face at given 3D tolerance.
Region face_region(const BRep& brep, int face, double tolerance);

// ═══════════════════════════════════════════════════════════════════════════
// Curve spans
// ═══════════════════════════════════════════════════════════════════════════

/// Shared curve reference over a directed parameter interval with optional UV shift.
struct Span {
    std::shared_ptr<const Curve> curve; // Referenced 2D or 3D curve.
    double t0 = 0.0; // Start parameter of directed span.
    double t1 = 0.0; // End parameter of directed span.
    std::array<double, 2> shift{0.0, 0.0}; // Whole-period UV translation for pcurves.

    /// Evaluate span point at normalized parameter s in [0, 1].
    Point at(double s) const;

    /// Return span with reversed traversal direction.
    Span reversed() const {
        return {curve, t1, t0, shift};
    }

    /// Extract standalone trimmed and shifted curve for this span.
    Curve copy() const;
};

/// Create non-owning span over an operand curve that outlives the span.
Span borrowed(const Curve& curve, double t0, double t1);

/// Create owning span covering the full domain of curve.
Span owned(Curve curve);

/// Return oriented pcurve span of an edge on a face, or empty span if absent.
Span pcurve_span(
    const BRep& brep,
    int edge,
    int face,
    BRepOrientation orientation
);

/// Return 3D curve span of a BRep edge over its active range.
Span edge_span(const BRep& brep, int edge);

// ═══════════════════════════════════════════════════════════════════════════
// Boolean data structure
// ═══════════════════════════════════════════════════════════════════════════

/// Vertex placement at a parameter along an edge or section curve.
struct Pave {
    int vertex = -1; // DS vertex index.
    double t = 0.0; // Curve parameter of vertex.
};

/// Monotone edge or section-curve segment bounded by two paves.
struct PaveBlock {
    int edge = -1; // DS edge index, or -1 for section block.
    int curve = -1; // DS section curve index when edge is -1.
    Pave first; // Start pave of segment.
    Pave last; // End pave of segment.
    int common = -1; // CommonBlock index, or -1 if unshared.
    double tolerance = 0.0; // Block-specific enlarged tolerance.
};

/// Equivalence class of coincident pave blocks across edges or faces.
struct CommonBlock {
    std::vector<int> blocks; // Member PaveBlock indices.
};

/// Boolean DS vertex with merged tolerance ball and same-domain link.
struct Vertex {
    Point point; // 3D vertex coordinates.
    double tolerance = 0.0; // Vertex tolerance radius.
    int operand = -1; // Source operand index, or -1 if new.
    int local = -1; // Source vertex index in operand.
    int sd = -1; // Merged same-domain target vertex, or -1.
    double reach = 0.0; // Extended overlap reach along incident edge.
    bool joint = false; // True when created solely between section pieces.
};

/// Boolean DS edge with active curve range, paves, and split blocks.
struct Edge {
    int operand = 0; // Source operand index.
    int local = 0; // Source edge index in operand.
    double tolerance = 0.0; // Edge tolerance radius.
    bool degenerated = false; // True for degenerate pole or apex edge.
    double t0 = 0.0; // Start parameter on 3D curve.
    double t1 = 0.0; // End parameter on 3D curve.
    std::shared_ptr<const Curve> piece; // Trimmed curve over [t0, t1] when shared.
    std::vector<Pave> paves; // Collected paves along edge.
    std::vector<int> blocks; // Split PaveBlock indices in parameter order.
    Box box; // Grown 3D bounding box of edge.
};

/// Boolean DS face with boundary edges, interior interferences, and UV region.
struct Face {
    int operand = 0; // Source operand index.
    int local = 0; // Source face index in operand.
    double tolerance = 0.0; // Face tolerance.
    std::vector<int> edges; // DS edge indices on face wires.
    std::vector<int> seams; // DS edge indices appearing twice on wires.
    std::vector<int> in_blocks; // PaveBlocks of other operand lying inside face.
    std::vector<int> sc_blocks; // Section PaveBlocks lying on face.
    std::vector<int> in_vertices; // Vertices intersecting face interior.
    Region region; // Sampled UV boundary classifier.
    NurbsSurface patch; // NURBS patch over region UV bounds.
    Box box; // Grown 3D bounding box of face.
};

/// Face-face intersection curve with 3D geometry, pcurves, and paves.
struct Section {
    int face_a = -1; // First intersecting DS face index.
    int face_b = -1; // Second intersecting DS face index.
    std::shared_ptr<const Curve> world; // 3D intersection curve.
    std::shared_ptr<const Curve> pcurve_a; // 2D pcurve on face_a.
    std::shared_ptr<const Curve> pcurve_b; // 2D pcurve on face_b.
    double tolerance = 0.0; // Working section tolerance during filling.
    std::vector<Pave> paves; // Paves collected along section curve.
    double reduced = 0.0; // Reduced post-filler edge tolerance.
};

/// Pole of a face that an end of a curve stands on within the tolerance of its vertex.
struct Pole {
    Point point; // Where the vertex of the pole is.
    double reach = 0.0; // Tolerance of that vertex.
    int axis = -1; // Parameter that is free at the pole, or -1 without a pole.
};

/// Recorded relation between two overlapping or unwalked faces.
struct FacePair {
    int face_a = -1; // First DS face index.
    int face_b = -1; // Second DS face index.
    bool same_domain = false; // True when faces share surface domain.
    bool alike = false; // True when normals align on shared domain.
    bool unwalked = false; // True when FF marching left pair unsectioned.
};

/// Nearest parameters of points on operand surfaces, kept over the readings of one boolean.
struct Feet {
    std::map<std::array<std::uint64_t, 4>, std::pair<double, double>> uv; // By surface and point.
    static constexpr std::size_t room = (std::size_t{80} << 20) / 96; // Entries in 80 MB.
};

/// Complete Boolean data structure over two BRep operands.
struct DS {
    std::array<const BRep*, 2> operands{}; // Pointers to input BRep operands.
    double fuzzy = 0.0; // Additional user fuzzy tolerance.
    std::vector<Vertex> vertices; // All operand and interference vertices.
    std::vector<Edge> edges; // All operand edges.
    std::vector<Face> faces; // All operand faces.
    std::vector<PaveBlock> blocks; // All split edge and section blocks.
    std::vector<CommonBlock> commons; // Coincident block equivalence groups.
    std::vector<Section> curves; // Face-face section curves.
    std::array<int, 2> vertex_offset{}; // Starting DS vertex index per operand.
    std::array<int, 2> edge_offset{}; // Starting DS edge index per operand.
    std::array<int, 2> face_offset{}; // Starting DS face index per operand.
    std::vector<FacePair> face_pairs; // Same-domain and unwalked face pairs.
    std::vector<std::array<int, 3>> ef_vertices; // Triples of (edge, face, new vertex).
    std::map<std::pair<int, int>, Span> pcurves; // Pcurve spans keyed by (block, DS face).
    std::vector<std::string> log; // Diagnostic log of unused or refused geometry.
    Feet* feet = nullptr; // Nearest parameters kept by the caller, or none.

    /// Return reference to input BRep operand 0 or 1.
    const BRep& brep(int operand) const {
        return *operands[operand];
    }

    /// Return full underlying 3D curve of DS edge e.
    const Curve& edge_curve(const Edge& e) const {
        const BRep& op = brep(e.operand);
        return op.m_curves_3d[op.m_edges[e.local].curve_3d_index];
    }

    /// Return underlying surface of DS face f.
    const Surface& face_surface(const Face& f) const {
        const BRep& op = brep(f.operand);
        return op.m_surfaces[op.m_faces[f.local].surface_index];
    }

    /// The parameters of a face's surface nearest to a point, kept for a NURBS while there is room.
    std::pair<double, double> foot(const Face& f, const Point& p) const {
        const Surface& surface = face_surface(f);

        if (feet == nullptr || surface.kind() != Surface::Kind::Nurbs)
            return surface.closest_parameters(p);

        const std::array<std::uint64_t, 4> key{
            reinterpret_cast<std::uintptr_t>(&surface),
            std::bit_cast<std::uint64_t>(p[0]),
            std::bit_cast<std::uint64_t>(p[1]),
            std::bit_cast<std::uint64_t>(p[2])
        };
        const std::map<std::array<std::uint64_t, 4>, std::pair<double, double>>::const_iterator
            found = feet->uv.find(key);

        if (found != feet->uv.end())
            return found->second;

        const std::pair<double, double> uv = surface.closest_parameters(p);

        if (feet->uv.size() < Feet::room)
            feet->uv.emplace(key, uv);

        return uv;
    }

    /// Return trimmed piece curve of DS edge e if present, else full curve.
    const Curve& curve_of(const Edge& e) const {
        if (e.piece)
            return *e.piece;
        return edge_curve(e);
    }

    /// Return surface of DS face f.
    const Surface& surface_of(const Face& f) const {
        return face_surface(f);
    }

    /// Follow same-domain links to canonical DS vertex index.
    int real(int v) const {
        while (vertices[v].sd >= 0)
            v = vertices[v].sd;
        return v;
    }

    /// Merge vertex group into one bounding vertex and return its index.
    int merge(const std::vector<int>& group);

    /// Append a new interference vertex and return its DS index.
    int add_vertex(const Point& p, double tolerance);

    /// Record same-domain or unwalked relation between two DS faces.
    void record_face_pair(
        int face_a,
        int face_b,
        bool same_domain,
        bool alike,
        bool unwalked
    );

    /// Return all face pairs marked same_domain.
    std::vector<std::array<int, 2>> same_domain_pairs() const;

    /// Return per-face sorted lists of unsectioned partner faces.
    std::vector<std::vector<int>> unsectioned_faces() const;

    /// Return the poles of DS face f that the end vertices of block b are.
    std::array<Pole, 2> poles(const PaveBlock& b, int f) const;

    /// Return true when block b comes from a degenerated edge.
    bool degenerated(const PaveBlock& b) const {
        return b.edge >= 0 && edges[b.edge].degenerated;
    }

    /// Return ordered canonical endpoint vertex pair of block b.
    std::pair<int, int> block_key(const PaveBlock& b) const {
        return std::minmax(real(b.first.vertex), real(b.last.vertex));
    }

    /// Return smallest member block index representing b's common block.
    int image(int b) const {
        if (blocks[b].common < 0)
            return b;
        const std::vector<int>& cb = commons[blocks[b].common].blocks;
        return *std::min_element(cb.begin(), cb.end());
    }

    /// Return all boundary, interior, and section blocks associated with face f.
    std::vector<int> face_blocks(int f) const;

    /// Return canonical vertices on wires or interior of face f.
    std::vector<int> face_vertices(int f) const;

    /// Return true when block b or a common twin bounds face f.
    bool face_bounded(int f, int b) const;

    /// Return true when block b lies on boundary or interior of face f.
    bool face_has(int f, int b) const;

    /// Return 3D curve carrying pave block b.
    const Curve& block_curve(const PaveBlock& b) const {
        if (b.edge >= 0)
            return curve_of(edges[b.edge]);
        return *curves[b.curve].world;
    }

    /// Return directed 3D curve span of pave block b.
    Span block_span(const PaveBlock& b) const {
        if (b.edge >= 0)
            return borrowed(edge_curve(edges[b.edge]), b.first.t, b.last.t);
        return Span{curves[b.curve].world, b.first.t, b.last.t, {}};
    }

    /// Return pcurve span on local_face corresponding to [t0, t1] on edge e.
    Span edge_pcurve(
        const Edge& e,
        int local_face,
        BRepOrientation orientation,
        double t0,
        double t1
    ) const;

    /// Evaluate 3D point at normalized parameter s along block b.
    Point block_point(const PaveBlock& b, double s) const;

    /// Return distance from point p to block b, or 1e300 if outside within.
    double off_block(const PaveBlock& b, const Point& p, double within = 1e300) const;

    /// Return effective tolerance of block b from block and carrier tolerances.
    double block_tolerance(const PaveBlock& b) const {
        if (b.edge >= 0)
            return std::max(b.tolerance, edges[b.edge].tolerance);
        return std::max(b.tolerance, curves[b.curve].tolerance);
    }

    /// Return true when block b collapsed inside a single vertex tolerance ball.
    bool micro(const PaveBlock& b) const {
        if (b.first.vertex != b.last.vertex)
            return false;
        const Vertex& v = vertices[b.first.vertex];
        return block_point(b, 0.5).distance(v.point) <= v.tolerance + block_tolerance(b);
    }

    /// Return all blocks in b's common block, or singleton {b}.
    std::vector<int> family(int b) const {
        if (blocks[b].common >= 0)
            return commons[blocks[b].common].blocks;
        return std::vector<int>{b};
    }
};

/// Build and fill Boolean data structure for two BRep operands.
DS fill(const BRep& a, const BRep& b, double fuzzy);

// ═══════════════════════════════════════════════════════════════════════════
// Curve and surface projection helpers
// ═══════════════════════════════════════════════════════════════════════════

/// Compute start point of a planar conic section on sphere, cylinder, or cone.
bool conic_origin(
    const Point& o,
    Vector n,
    int kind,
    const Point& c,
    const Vector& axis,
    double size,
    const Point& fallback,
    Point& origin
);

/// Decompose flat degree-1x1 non-rational patch into origin and edge vectors.
bool affine_patch(
    const NurbsSurface& surface,
    Point& origin,
    Vector& a,
    Vector& b
);

/// Project 3D curve interval [t0, t1] onto surface UV, entering the pole each end stands on.
Curve project(
    const Curve& curve,
    double t0,
    double t1,
    const Surface& surface,
    const std::array<Pole, 2>& poles = {}
);

/// Find parameter in [lo, hi] of curve point nearest to p.
double parameter(
    const Curve& curve,
    const Point& p,
    double lo,
    double hi
);

/// Convert NURBS parameter t to true analytic parameter of curve.
double true_parameter(const Curve& curve, double t);

/// Convert NURBS parameters (u, v) to true analytic parameters of surface.
Point true_parameters(const Surface& surface, double u, double v);

/// Return default polyline sample count for curve.
int samples(const Curve& curve);

/// Return true when curve is a line or degree-1 NURBS polyline.
bool straight(const Curve& curve);

/// Map interval [t0, t1] affinely from domain onto pcurve's domain.
Span ranged(
    const std::shared_ptr<const Curve>& pcurve,
    std::pair<double, double> domain,
    double t0,
    double t1
);

/// Return true when any Bezier span hull boxes of na and nb overlap within gap.
bool nurbs_spans_overlap(const NurbsCurve& na, const NurbsCurve& nb, double gap);

/// Compute exact grown 3D box of an elementary analytic surface over uv_box.
bool analytic_surface_box(
    const Surface& s,
    const std::array<double, 4>& uv_box,
    double grow,
    Box& out
);

}
