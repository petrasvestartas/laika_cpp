#include "remesh_cdt.h"
#include "int128.h"
#include "session_config.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace laika_cpp {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Integer geometry
// ═══════════════════════════════════════════════════════════════════════════
constexpr size_t NULL_IDX = static_cast<size_t>(-1);
constexpr double TARGET_INT_SPAN = 5e8;

/// Centered scaling mapping 2D floating-point rings into exact integer grid coordinates.
struct CdtFrame {
    double cx = 0.0; // Bounding-box midpoint X.
    double cy = 0.0; // Bounding-box midpoint Y.
    double scale = 1e6; // Uniform coordinate scale factor.
};

/// Hash of an integer point.
struct Point64Hash {
    size_t operator()(const std::array<int64_t, 2>& p) const noexcept {

        const size_t h = std::hash<int64_t>()(p[0]);

        return h ^ (std::hash<int64_t>()(p[1]) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
    }
};

/// Round to the nearest int64.
int64_t to_int64(double x) {
    return static_cast<int64_t>(std::round(x));
}

/// Scale a 2D point to centered integer coordinates.
std::array<int64_t, 2> to_point64(const std::pair<double, double>& p, const CdtFrame& frame) {
    return {
        to_int64((p.first - frame.cx) * frame.scale),
        to_int64((p.second - frame.cy) * frame.scale)
    };
}

/// Exact sign of the turn p1 -> p2 -> p3.
int cross_sign(
    const std::array<int64_t, 2>& p1,
    const std::array<int64_t, 2>& p2,
    const std::array<int64_t, 2>& p3
) {

    const Int128 cp =
        Int128(p2[0] - p1[0]) * Int128(p3[1] - p2[1]) -
        Int128(p2[1] - p1[1]) * Int128(p3[0] - p2[0]);

    return cp.sign();
}

/// True when path vertex `cur` adds nothing between `prev` and `next`: it repeats `prev`, or `next` lies back along the way it came; a vertex that only continues straight on stays, since every input vertex must reach the triangulation.
bool redundant(const std::array<int64_t, 2>& prev, const std::array<int64_t, 2>& cur, const std::array<int64_t, 2>& next) {

    if (cross_sign(prev, cur, next) != 0)
        return false;

    const double dx = (double)(cur[0] - prev[0]);
    const double dy = (double)(cur[1] - prev[1]);

    return dx * (double)(next[0] - cur[0]) + dy * (double)(next[1] - cur[1]) <= 0.0;
}

/// True when p1 -> p2 -> p3 turns left.
bool left_turning(const std::array<int64_t, 2>& p1, const std::array<int64_t, 2>& p2, const std::array<int64_t, 2>& p3) {
    return cross_sign(p1, p2, p3) < 0;
}

/// True when p1 -> p2 -> p3 turns right.
bool right_turning(const std::array<int64_t, 2>& p1, const std::array<int64_t, 2>& p2, const std::array<int64_t, 2>& p3) {
    return cross_sign(p1, p2, p3) > 0;
}

/// True when a is swept before b: higher y first, then lower x.
bool sweep_before(const std::array<int64_t, 2>& a, const std::array<int64_t, 2>& b) {

    if (a[1] == b[1])
        return a[0] < b[0];

    return a[1] > b[1];
}

/// Squared distance between two integer points.
double dist_sqr(const std::array<int64_t, 2>& a, const std::array<int64_t, 2>& b) {

    const double dx = static_cast<double>(a[0] - b[0]);
    const double dy = static_cast<double>(a[1] - b[1]);

    return dx * dx + dy * dy;
}

/// Exact sign of the circumcircle determinant for triangle (a, b, c) and point d.
int in_circle_sign(
    const std::array<int64_t, 2>& a,
    const std::array<int64_t, 2>& b,
    const std::array<int64_t, 2>& c,
    const std::array<int64_t, 2>& d
) {

    const int64_t m00 = a[0] - d[0];
    const int64_t m01 = a[1] - d[1];
    const int64_t m02 = m00 * m00 + m01 * m01;
    const int64_t m10 = b[0] - d[0];
    const int64_t m11 = b[1] - d[1];
    const int64_t m12 = m10 * m10 + m11 * m11;
    const int64_t m20 = c[0] - d[0];
    const int64_t m21 = c[1] - d[1];
    const int64_t m22 = m20 * m20 + m21 * m21;
    const Int128 det =
        Int128(m00) * (Int128(m11) * m22 - Int128(m21) * m12) -
        Int128(m10) * (Int128(m01) * m22 - Int128(m21) * m02) +
        Int128(m20) * (Int128(m01) * m12 - Int128(m11) * m02);

    return det.sign();
}

/// Squared distance from p to the segment a-b.
double dist_sqr_segment(const std::array<int64_t, 2>& p, const std::array<int64_t, 2>& a, const std::array<int64_t, 2>& b) {

    const double dx = static_cast<double>(b[0] - a[0]);
    const double dy = static_cast<double>(b[1] - a[1]);
    const double ax = static_cast<double>(p[0] - a[0]);
    const double ay = static_cast<double>(p[1] - a[1]);
    const double q = ax * dx + ay * dy;

    if (q < 0)
        return dist_sqr(p, a);

    if (q > dx * dx + dy * dy)
        return dist_sqr(p, b);

    return (ax * dy - dx * ay) * (ax * dy - dx * ay) / (dx * dx + dy * dy);
}

/// True when a1-a2 and b1-b2 cross strictly inside both segments.
bool segments_intersect(
    const std::array<int64_t, 2>& a1,
    const std::array<int64_t, 2>& a2,
    const std::array<int64_t, 2>& b1,
    const std::array<int64_t, 2>& b2
) {

    if (a1 == b1 || a2 == b1 || a2 == b2 || a1 == b2)
        return false;

    const int64_t dy1 = a2[1] - a1[1];
    const int64_t dx1 = a2[0] - a1[0];
    const int64_t dy2 = b2[1] - b1[1];
    const int64_t dx2 = b2[0] - b1[0];
    const Int128 cp = Int128(dy1) * dx2 - Int128(dy2) * dx1;

    if (cp == 0)
        return false;

    const int64_t rx = a1[0] - b1[0];
    const int64_t ry = a1[1] - b1[1];
    const Int128 t = Int128(rx) * dy2 - Int128(ry) * dx2;

    if (t >= 0 && (cp < 0 || t >= cp))
        return false;

    if (t < 0 && (cp > 0 || t <= cp))
        return false;

    const Int128 u = Int128(rx) * dy1 - Int128(ry) * dx1;

    if (u >= 0)
        return cp > 0 && u < cp;

    return cp < 0 && u > cp;
}

/// True when q lies on the segment a-b strictly between its ends.
bool strictly_between(
    const std::array<int64_t, 2>& a,
    const std::array<int64_t, 2>& q,
    const std::array<int64_t, 2>& b
) {
    if (q == a || q == b || cross_sign(a, q, b) != 0)
        return false;
    return std::min(a[0], b[0]) <= q[0] && q[0] <= std::max(a[0], b[0])
        && std::min(a[1], b[1]) <= q[1] && q[1] <= std::max(a[1], b[1]);
}

/// Index before i on a ring of n.
size_t prev_index(size_t i, size_t n) {
    return i == 0 ? n - 1 : i - 1;
}

/// Index after i on a ring of n.
size_t next_index(size_t i, size_t n) {
    return (i + 1) % n;
}

/// Advance i to the next vertex that ends a rising run and starts a falling one; false when the path is flat.
bool find_loc_min(const std::vector<std::array<int64_t, 2>>& path, size_t& i) {

    const size_t n = path.size();

    if (n < 3)
        return false;

    const size_t i0 = i;
    size_t k = next_index(i, n);

    while (path[k][1] <= path[i][1]) {
        i = k;
        k = next_index(k, n);

        if (i == i0)
            return false;
    }

    while (path[k][1] >= path[i][1]) {
        i = k;
        k = next_index(k, n);
    }

    return true;
}

// ═══════════════════════════════════════════════════════════════════════════
// Sweep graph
// ═══════════════════════════════════════════════════════════════════════════
/// Boundary side of an edge, or loose for a diagonal.
enum class EdgeKind {
    loose, // Diagonal between two boundary edges.
    ascend, // Boundary edge on the left side.
    descend, // Boundary edge on the right side.
};

/// Sweep vertex with its incident edges.
struct Vertex {
    std::array<int64_t, 2> pt; // Integer position.
    std::vector<size_t> edges; // Edges touching the vertex.
    bool inner_lm = false; // True at a local minimum of a hole.
};

/// Sweep edge with its endpoints, triangles and active-list links.
struct Edge {
    size_t vl = NULL_IDX; // Left vertex.
    size_t vr = NULL_IDX; // Right vertex.
    size_t vb = NULL_IDX; // Bottom vertex.
    size_t vt = NULL_IDX; // Top vertex.
    EdgeKind kind = EdgeKind::loose; // Boundary side or loose diagonal.
    size_t tri_a = NULL_IDX; // First triangle.
    size_t tri_b = NULL_IDX; // Second triangle.
    bool active = false; // True while on the active list.
    size_t next = NULL_IDX; // Next active edge.
    size_t prev = NULL_IDX; // Previous active edge.
};

/// Triangle on three edges.
struct Tri {
    std::array<size_t, 3> edges; // Edge indices.
};

/// Sweep-line constrained Delaunay: boundary edges ascend on the left and descend on the right, diagonals are loose.
class Delaunay {
private:
    std::vector<Vertex> vs; // Vertices.
    std::vector<Edge> es; // Edges.
    std::vector<Tri> ts; // Triangles.
    std::vector<size_t> pending; // Loose edges waiting to be legalized.
    std::vector<size_t> horz; // Horizontal edges deferred from the current row.
    std::vector<size_t> loc_mins; // Hole local minima on the current row.
    size_t lowermost = NULL_IDX; // Lowest vertex of the outer path.
    size_t first_active = NULL_IDX; // Head of the active edge list.

public:

    /// Triangles of the paths, empty when they hold no polygon or a hole cannot be connected.
    std::vector<std::array<std::array<int64_t, 2>, 3>> execute(const std::vector<std::vector<std::array<int64_t, 2>>>& paths);

private:

    /// True when both ends of e share a row.
    bool is_horizontal(size_t e) const;

    /// An edge is done with two triangles, or with one when it is a boundary edge.
    bool completed(size_t e) const;

    /// The endpoint of e that is not v.
    size_t other(size_t e, size_t v) const;

    /// Append a vertex and return its index.
    size_t add_vertex(const std::array<int64_t, 2>& p);

    /// Prepend e to the doubly-linked active list.
    void add_active(size_t e);

    /// Unlink e from the active list and from both endpoint edge lists.
    void remove_active(size_t e);

    /// Drop e from the edge list of v.
    void remove_from_vertex(size_t v, size_t e);

    /// New edge between v1 and v2; loose edges go straight to the active list and the legalize queue.
    size_t create_edge(size_t v1, size_t v2, EdgeKind kind);

    /// New triangle on three edges; an edge leaves the active list when it is completed.
    size_t create_tri(size_t e1, size_t e2, size_t e3);

    /// Shorten long_e to end at short_e's top and continue it with a new edge to the old top.
    void split_edge(size_t long_e, size_t short_e);

    /// Split the longer of two collinear non-horizontal edges leaving v downwards.
    void split_collinear(size_t v);

    /// Merge coincident vertices that are neighbours in sweep order into the first one.
    void merge_duplicates(const std::vector<size_t>& order);

    /// Edge of v1 that reaches v2, a loose one or one of the preferred kind first.
    size_t find_linking_edge(size_t v1, size_t v2, bool prefer_ascend) const;

    /// True when an active horizontal edge lies on the row of v1 between v1 and v2.
    bool horizontal_between(size_t v1, size_t v2) const;

    /// Nearest active edge spanning the x of v_above below it, NULL_IDX when there is none.
    size_t edge_below(size_t v_above) const;

    /// Endpoint of e_below visible from v_above, moved past every active edge crossing the connection.
    size_t visible_vertex(size_t e_below, size_t v_above) const;

    /// The vertex of an active edge nearest v_to on the segment from v_from, v_from when the way
    /// is clear: a connection through a vertex would leave that vertex inside an edge.
    size_t vertex_on_the_way(size_t v_from, size_t v_to) const;

    /// Connect a hole local minimum to the visible vertex of the nearest active edge below it.
    size_t create_loc_min_edge(size_t v_above);

    /// Tightest active fan candidate around pivot on the left (or right) side of edge, turns read with the side as sign; NULL_IDX when there is none.
    size_t fan_vertex(size_t edge, size_t pivot, bool left, size_t& e_alt) const;

    /// Fan triangles around pivot on one side of edge, walking onto each new diagonal, never below min_y.
    void triangulate_fan(size_t edge, size_t pivot, int64_t min_y, bool left);

    /// Of the two edges of tri other than edge, a gets the one touching vl and b the other; returns the far vertex.
    size_t opposite(size_t tri, size_t edge, size_t vl, size_t& a, size_t& b) const;

    /// Give tri the edges (edge, e1, e2) and move e1/e2 from the other triangle onto it.
    void rewire(size_t tri, size_t other, size_t edge, size_t e1, size_t e2);

    /// Flip edge when the far vertex of one triangle lies inside the circumcircle of the other.
    void force_legal(size_t edge);

    /// Walk the path from i back round to i0 creating boundary edges, keeping every vertex that continues the path; false when the step budget of a degenerate path is blown.
    bool walk_path(const std::vector<std::array<int64_t, 2>>& path, size_t i0, size_t i, size_t v0);

    /// Detach the edges of every vertex added since start.
    void discard(size_t start);

    /// Register one closed path; paths that are flat, degenerate or too tiny to hold a triangle are dropped.
    void add_path(const std::vector<std::array<int64_t, 2>>& path);

    /// Register every path; false when none survives.
    bool add_paths(const std::vector<std::vector<std::array<int64_t, 2>>>& paths);

    /// The outer path was wound clockwise: swap the hole flags and the boundary sides.
    void flip_winding();

    /// Connect and fan the hole local minima collected on the finished row; false when one cannot be reached.
    bool sweep_loc_mins(int64_t curr_y);

    /// Fan the horizontal edges deferred from the finished row, passing over them again while a pass still adds triangles: on a straight run of horizontals each fan needs the diagonal the fan of its neighbour creates, whichever is visited first.
    void sweep_horizontals(int64_t curr_y, bool last_row);

    /// Activate the boundary edges starting at v and fan the ones ending at it.
    void sweep_vertex(size_t v);

    /// Sweep the vertices top to bottom filling triangles row by row; false when a hole cannot be connected.
    bool sweep(const std::vector<size_t>& order);

    /// Flip loose edges until Delaunay, capped so near-cocircular integer points cannot flip-flop forever.
    void legalize();

    /// Both ends of edge 0 and the far end of edge 1.
    std::array<std::array<int64_t, 2>, 3> tri_points(const Tri& t) const;

    /// Counter-clockwise triangles, flat ones dropped.
    std::vector<std::array<std::array<int64_t, 2>, 3>> triangles() const;
};

bool Delaunay::is_horizontal(size_t e) const {
    return vs[es[e].vb].pt[1] == vs[es[e].vt].pt[1];
}

bool Delaunay::completed(size_t e) const {

    if (es[e].tri_a == NULL_IDX)
        return false;

    if (es[e].tri_b != NULL_IDX)
        return true;

    return es[e].kind != EdgeKind::loose;
}

size_t Delaunay::other(size_t e, size_t v) const {
    return es[e].vb == v ? es[e].vt : es[e].vb;
}

size_t Delaunay::add_vertex(const std::array<int64_t, 2>& p) {

    vs.push_back(Vertex{p, {}, false});

    return vs.size() - 1;
}

void Delaunay::add_active(size_t e) {

    if (es[e].active)
        return;

    es[e].prev = NULL_IDX;
    es[e].next = first_active;
    es[e].active = true;

    if (first_active != NULL_IDX)
        es[first_active].prev = e;

    first_active = e;
}

void Delaunay::remove_active(size_t e) {

    remove_from_vertex(es[e].vb, e);
    remove_from_vertex(es[e].vt, e);

    const size_t prev = es[e].prev;
    const size_t next = es[e].next;

    if (next != NULL_IDX)
        es[next].prev = prev;

    if (prev != NULL_IDX)
        es[prev].next = next;

    es[e].active = false;

    if (first_active == e)
        first_active = next;
}

void Delaunay::remove_from_vertex(size_t v, size_t e) {

    std::vector<size_t>& edges = vs[v].edges;
    const auto it = std::find(edges.begin(), edges.end(), e);

    if (it != edges.end())
        edges.erase(it);
}

size_t Delaunay::create_edge(size_t v1, size_t v2, EdgeKind kind) {

    const size_t e = es.size();
    es.push_back(Edge());

    const std::array<int64_t, 2> p1 = vs[v1].pt;
    const std::array<int64_t, 2> p2 = vs[v2].pt;

    es[e].vb = p1[1] < p2[1] ? v2 : v1;
    es[e].vt = p1[1] < p2[1] ? v1 : v2;
    es[e].vl = p1[0] <= p2[0] ? v1 : v2;
    es[e].vr = p1[0] <= p2[0] ? v2 : v1;
    es[e].kind = kind;

    vs[v1].edges.push_back(e);
    vs[v2].edges.push_back(e);

    if (kind == EdgeKind::loose) {
        pending.push_back(e);
        add_active(e);
    }

    return e;
}

size_t Delaunay::create_tri(size_t e1, size_t e2, size_t e3) {

    const size_t t = ts.size();
    ts.push_back(Tri{{e1, e2, e3}});

    for (size_t e : {e1, e2, e3}) {
        if (es[e].tri_a != NULL_IDX) {
            es[e].tri_b = t;
            remove_active(e);
        } else {
            es[e].tri_a = t;

            if (es[e].kind != EdgeKind::loose)
                remove_active(e);
        }
    }

    return t;
}

void Delaunay::split_edge(size_t long_e, size_t short_e) {

    const size_t old_t = es[long_e].vt;
    const size_t new_t = es[short_e].vt;

    remove_from_vertex(old_t, long_e);
    es[long_e].vt = new_t;

    if (es[long_e].vl == old_t)
        es[long_e].vl = new_t;
    else
        es[long_e].vr = new_t;

    vs[new_t].edges.push_back(long_e);
    create_edge(new_t, old_t, es[long_e].kind);
}

void Delaunay::split_collinear(size_t v) {

    const std::vector<size_t> snapshot = vs[v].edges;

    for (size_t e1 : snapshot) {
        if (is_horizontal(e1) || es[e1].vb != v)
            continue;

        for (size_t e2 : snapshot) {
            if (e2 == e1 || es[e2].vb != v)
                continue;

            const std::array<int64_t, 2> t1 = vs[es[e1].vt].pt;
            const std::array<int64_t, 2> t2 = vs[es[e2].vt].pt;

            if (t1[1] == t2[1] || cross_sign(t1, vs[v].pt, t2) != 0)
                continue;

            if (t1[1] < t2[1])
                split_edge(e1, e2);
            else
                split_edge(e2, e1);

            break;
        }
    }
}

void Delaunay::merge_duplicates(const std::vector<size_t>& order) {

    size_t v1 = order[0];

    for (size_t k = 1; k < order.size(); ++k) {
        const size_t v2 = order[k];

        if (vs[v1].pt != vs[v2].pt) {
            v1 = v2;
            continue;
        }

        if (!vs[v1].inner_lm || !vs[v2].inner_lm)
            vs[v1].inner_lm = false;

        for (size_t e : vs[v2].edges) {
            if (es[e].vb == v2)
                es[e].vb = v1;
            else
                es[e].vt = v1;

            if (es[e].vl == v2)
                es[e].vl = v1;
            else
                es[e].vr = v1;
        }

        vs[v1].edges.insert(vs[v1].edges.end(), vs[v2].edges.begin(), vs[v2].edges.end());
        vs[v2].edges.clear();
        split_collinear(v1);
    }
}

size_t Delaunay::find_linking_edge(size_t v1, size_t v2, bool prefer_ascend) const {

    size_t res = NULL_IDX;

    for (size_t e : vs[v1].edges) {
        if (es[e].vl != v2 && es[e].vr != v2)
            continue;

        if (es[e].kind == EdgeKind::loose || (es[e].kind == EdgeKind::ascend) == prefer_ascend)
            return e;

        res = e;
    }

    return res;
}

bool Delaunay::horizontal_between(size_t v1, size_t v2) const {

    const int64_t y = vs[v1].pt[1];
    const int64_t lo = std::min(vs[v1].pt[0], vs[v2].pt[0]);
    const int64_t hi = std::max(vs[v1].pt[0], vs[v2].pt[0]);
    size_t e = first_active;

    while (e != NULL_IDX) {
        const std::array<int64_t, 2> pl = vs[es[e].vl].pt;
        const std::array<int64_t, 2> pr = vs[es[e].vr].pt;

        if (pl[1] == y && pr[1] == y && pl[0] >= lo && pr[0] <= hi && (pl[0] != lo || pl[0] != hi))
            return true;

        e = es[e].next;
    }

    return false;
}

size_t Delaunay::edge_below(size_t v_above) const {

    const std::array<int64_t, 2> pa = vs[v_above].pt;
    size_t best = NULL_IDX;
    double best_d = -1.0;
    size_t e = first_active;

    while (e != NULL_IDX) {
        const std::array<int64_t, 2> pl = vs[es[e].vl].pt;
        const std::array<int64_t, 2> pr = vs[es[e].vr].pt;
        const bool spans = pl[0] <= pa[0] && pr[0] >= pa[0] && vs[es[e].vb].pt[1] >= pa[1];

        if (spans && es[e].vb != v_above && es[e].vt != v_above && !left_turning(pl, pa, pr)) {
            const double d = dist_sqr_segment(pa, pl, pr);

            if (best == NULL_IDX || d < best_d) {
                best = e;
                best_d = d;
            }
        }

        e = es[e].next;
    }

    return best;
}

size_t Delaunay::visible_vertex(size_t e_below, size_t v_above) const {

    const std::array<int64_t, 2> pa = vs[v_above].pt;
    size_t best = vs[es[e_below].vt].pt[1] <= pa[1] ? es[e_below].vb : es[e_below].vt;
    const bool left = vs[best].pt[0] < pa[0];
    size_t e = first_active;

    while (e != NULL_IDX) {
        const std::array<int64_t, 2> pb = vs[best].pt;
        const std::array<int64_t, 2> pl = vs[es[e].vl].pt;
        const std::array<int64_t, 2> pr = vs[es[e].vr].pt;
        const std::array<int64_t, 2> eb = vs[es[e].vb].pt;
        const std::array<int64_t, 2> et = vs[es[e].vt].pt;
        const bool spans = left ? (pr[0] > pb[0] && pl[0] < pa[0]) : (pl[0] < pb[0] && pr[0] > pa[0]);

        if (spans && eb[1] > pa[1] && et[1] < pb[1] && segments_intersect(eb, et, pb, pa))
            best = et[1] > pa[1] ? es[e].vt : es[e].vb;

        e = es[e].next;
    }

    return vertex_on_the_way(best, v_above);
}

size_t Delaunay::vertex_on_the_way(size_t v_from, size_t v_to) const {
    const std::array<int64_t, 2> pa = vs[v_to].pt;
    size_t best = v_from;
    for (bool moved = true; moved;) {
        moved = false;
        for (size_t e = first_active; e != NULL_IDX; e = es[e].next) {
            for (const size_t v : {es[e].vb, es[e].vt}) {
                if (strictly_between(vs[best].pt, vs[v].pt, pa)) {
                    best = v;
                    moved = true;
                }
            }
        }
    }
    return best;
}

size_t Delaunay::create_loc_min_edge(size_t v_above) {

    const size_t below = edge_below(v_above);

    if (below == NULL_IDX)
        return NULL_IDX;

    return create_edge(visible_vertex(below, v_above), v_above, EdgeKind::loose);
}

size_t Delaunay::fan_vertex(size_t edge, size_t pivot, bool left, size_t& e_alt) const {

    const size_t v = other(edge, pivot);
    const int side = left ? 1 : -1;
    size_t v_alt = NULL_IDX;
    e_alt = NULL_IDX;

    for (size_t e : vs[pivot].edges) {
        if (e == edge || !es[e].active)
            continue;

        const size_t vx = other(e, pivot);

        if (vx == v)
            continue;

        const int sign = side * cross_sign(vs[v].pt, vs[pivot].pt, vs[vx].pt);

        if (sign == 0) {
            if ((vs[v].pt[0] > vs[pivot].pt[0]) == (vs[pivot].pt[0] > vs[vx].pt[0]))
                continue;
        } else if (sign > 0 || (v_alt != NULL_IDX && side * cross_sign(vs[vx].pt, vs[pivot].pt, vs[v_alt].pt) >= 0)) {
            continue;
        }

        v_alt = vx;
        e_alt = e;
    }

    return v_alt;
}

void Delaunay::triangulate_fan(size_t edge, size_t pivot, int64_t min_y, bool left) {

    const size_t max_fan = 2 * vs.size() + 2;

    for (size_t step = 0; step < max_fan; ++step) {
        size_t e_alt = NULL_IDX;
        const size_t v_alt = fan_vertex(edge, pivot, left, e_alt);

        if (v_alt == NULL_IDX || vs[v_alt].pt[1] < min_y)
            return;

        const EdgeKind kind_below = left ? EdgeKind::ascend : EdgeKind::descend;
        const EdgeKind kind_above = left ? EdgeKind::descend : EdgeKind::ascend;

        if (vs[v_alt].pt[1] < vs[pivot].pt[1] && es[e_alt].kind == kind_below)
            return;

        if (vs[v_alt].pt[1] > vs[pivot].pt[1] && es[e_alt].kind == kind_above)
            return;

        const size_t v = other(edge, pivot);
        const bool prefer_ascend = left ? vs[v_alt].pt[1] < vs[v].pt[1] : vs[v_alt].pt[1] > vs[v].pt[1];
        size_t ex = find_linking_edge(v_alt, v, prefer_ascend);

        if (ex == NULL_IDX) {
            if (vs[v_alt].pt[1] == vs[v].pt[1] && vs[v].pt[1] == min_y && horizontal_between(v_alt, v))
                return;

            ex = create_edge(v_alt, v, EdgeKind::loose);
        }

        if (left)
            create_tri(edge, e_alt, ex);
        else
            create_tri(edge, ex, e_alt);

        if (completed(ex))
            return;

        edge = ex;
        pivot = v_alt;
    }
}

size_t Delaunay::opposite(size_t tri, size_t edge, size_t vl, size_t& a, size_t& b) const {

    size_t far = NULL_IDX;

    for (size_t e : ts[tri].edges) {
        if (e == edge)
            continue;

        if (es[e].vl == vl) {
            a = e;
            far = es[e].vr;
        } else if (es[e].vr == vl) {
            a = e;
            far = es[e].vl;
        } else {
            b = e;
        }
    }

    return far;
}

void Delaunay::rewire(size_t tri, size_t other, size_t edge, size_t e1, size_t e2) {

    ts[tri].edges = {edge, e1, e2};

    for (size_t e : {e1, e2}) {
        if (es[e].kind == EdgeKind::loose)
            pending.push_back(e);

        if (es[e].tri_a == tri || es[e].tri_b == tri)
            continue;

        if (es[e].tri_a == other)
            es[e].tri_a = tri;
        else if (es[e].tri_b == other)
            es[e].tri_b = tri;
    }
}

void Delaunay::force_legal(size_t edge) {

    const size_t ta = es[edge].tri_a;
    const size_t tb = es[edge].tri_b;

    if (ta == NULL_IDX || tb == NULL_IDX)
        return;

    const size_t vl = es[edge].vl;
    const size_t vr = es[edge].vr;
    size_t a1 = NULL_IDX;
    size_t b1 = NULL_IDX;
    size_t a2 = NULL_IDX;
    size_t b2 = NULL_IDX;
    const size_t va = opposite(ta, edge, vl, a1, b1);
    const size_t vb = opposite(tb, edge, vl, a2, b2);

    if (va == NULL_IDX || vb == NULL_IDX || b1 == NULL_IDX || b2 == NULL_IDX)
        return;

    const int side_a = cross_sign(vs[vl].pt, vs[vr].pt, vs[va].pt);
    const int side_b = cross_sign(vs[vl].pt, vs[vr].pt, vs[vb].pt);

    if (side_a == 0 || side_b == 0 || side_a == side_b)
        return;

    const int quad_l = cross_sign(vs[va].pt, vs[vb].pt, vs[vl].pt);
    const int quad_r = cross_sign(vs[va].pt, vs[vb].pt, vs[vr].pt);

    if (quad_l == 0 || quad_r == 0 || quad_l == quad_r)
        return;

    const int ict = in_circle_sign(
        vs[va].pt,
        vs[vl].pt,
        vs[vr].pt,
        vs[vb].pt
    );

    if (ict == 0 || right_turning(vs[va].pt, vs[vl].pt, vs[vr].pt) == (ict < 0))
        return;

    es[edge].vl = va;
    es[edge].vr = vb;
    rewire(ta, tb, edge, a1, a2);
    rewire(tb, ta, edge, b1, b2);
}

bool Delaunay::walk_path(const std::vector<std::array<int64_t, 2>>& path, size_t i0, size_t i, size_t v0) {

    const size_t n = path.size();
    const size_t budget = 16 * n + 256;
    size_t steps = 0;
    size_t v_prev = v0;

    while (steps < budget) {
        ++steps;

        loc_mins.push_back(v_prev);

        if (lowermost == NULL_IDX || sweep_before(vs[v_prev].pt, vs[lowermost].pt))
            lowermost = v_prev;

        size_t i_next = next_index(i, n);

        if (redundant(vs[v_prev].pt, path[i], path[i_next])) {
            i = i_next;
            continue;
        }

        while (path[i][1] <= vs[v_prev].pt[1]) {
            if (++steps > budget)
                return false;

            const size_t v = add_vertex(path[i]);

            create_edge(v_prev, v, EdgeKind::ascend);
            v_prev = v;
            i = i_next;
            i_next = next_index(i, n);

            while (redundant(vs[v_prev].pt, path[i], path[i_next])) {
                if (++steps > budget)
                    return false;

                i = i_next;
                i_next = next_index(i, n);
            }
        }

        size_t v_prev_prev = v_prev;

        while (i != i0 && path[i][1] >= vs[v_prev].pt[1]) {
            if (++steps > budget)
                return false;

            const size_t v = add_vertex(path[i]);

            create_edge(v, v_prev, EdgeKind::descend);
            v_prev_prev = v_prev;
            v_prev = v;
            i = i_next;
            i_next = next_index(i, n);

            while (redundant(vs[v_prev].pt, path[i], path[i_next])) {
                if (++steps > budget)
                    return false;

                i = i_next;
                i_next = next_index(i, n);
            }
        }

        if (i == i0) {
            create_edge(v0, v_prev, EdgeKind::descend);

            return true;
        }

        if (left_turning(vs[v_prev_prev].pt, vs[v_prev].pt, path[i]))
            vs[v_prev].inner_lm = true;
    }

    return false;
}

void Delaunay::discard(size_t start) {

    for (size_t v = start; v < vs.size(); ++v)
        vs[v].edges.clear();
}

void Delaunay::add_path(const std::vector<std::array<int64_t, 2>>& path) {

    const size_t n = path.size();
    size_t i = 0;

    if (!find_loc_min(path, i))
        return;

    const size_t i0 = i;
    size_t i_prev = prev_index(i, n);

    while (path[i_prev] == path[i])
        i_prev = prev_index(i_prev, n);

    size_t i_next = next_index(i, n);

    while (cross_sign(path[i_prev], path[i], path[i_next]) == 0) {
        if (!find_loc_min(path, i) || i == i0)
            return;

        i_prev = prev_index(i, n);

        while (path[i_prev] == path[i])
            i_prev = prev_index(i_prev, n);

        i_next = next_index(i, n);
    }

    const size_t start = vs.size();
    const size_t v0 = add_vertex(path[i]);

    if (left_turning(path[i_prev], path[i], path[i_next]))
        vs[v0].inner_lm = true;

    if (!walk_path(path, i0, i_next, v0)) {
        discard(start);

        return;
    }

    const size_t count = vs.size() - start;
    const bool tiny = start > 0 && count == 3 &&
        (dist_sqr(vs[start].pt, vs[start + 1].pt) <= 1 || dist_sqr(vs[start + 1].pt, vs[start + 2].pt) <= 1 ||
         dist_sqr(vs[start + 2].pt, vs[start].pt) <= 1);

    if (count < 3 || tiny)
        discard(start);
}

bool Delaunay::add_paths(const std::vector<std::vector<std::array<int64_t, 2>>>& paths) {

    size_t total = 0;

    for (const std::vector<std::array<int64_t, 2>>& path : paths)
        total += path.size();

    if (total == 0)
        return false;

    vs.reserve(total);
    es.reserve(total);

    for (const std::vector<std::array<int64_t, 2>>& path : paths)
        add_path(path);

    return vs.size() > 2;
}

void Delaunay::flip_winding() {

    for (size_t v : loc_mins)
        vs[v].inner_lm = !vs[v].inner_lm;

    for (Edge& e : es)
        if (e.kind == EdgeKind::ascend)
            e.kind = EdgeKind::descend;
        else if (e.kind == EdgeKind::descend)
            e.kind = EdgeKind::ascend;
}

bool Delaunay::sweep_loc_mins(int64_t curr_y) {

    while (!loc_mins.empty()) {
        const size_t lm = loc_mins.back();
        loc_mins.pop_back();

        const size_t e = create_loc_min_edge(lm);

        if (e == NULL_IDX)
            return false;

        const size_t vb = es[e].vb;

        if (is_horizontal(e)) {
            triangulate_fan(e, vb, curr_y, es[e].vl == vb);
        } else {
            triangulate_fan(e, vb, curr_y, true);

            if (!completed(e))
                triangulate_fan(e, vb, curr_y, false);
        }

        if (vs[lm].edges.size() < 2)
            continue;

        add_active(vs[lm].edges[0]);
        add_active(vs[lm].edges[1]);
    }

    return true;
}

void Delaunay::sweep_horizontals(int64_t curr_y, bool last_row) {

    const std::vector<size_t> deferred = std::move(horz);
    bool progress = true;
    horz.clear();

    while (progress) {
        progress = false;

        for (const size_t e : deferred) {
            if (completed(e))
                continue;

            const size_t before = ts.size();

            if (es[e].vb == es[e].vl) {
                if (last_row || es[e].kind == EdgeKind::ascend)
                    triangulate_fan(e, es[e].vb, curr_y, true);
            } else if (!last_row && es[e].kind == EdgeKind::descend) {
                triangulate_fan(e, es[e].vb, curr_y, false);
            }

            progress = progress || ts.size() > before;
        }
    }
}

void Delaunay::sweep_vertex(size_t v) {

    for (int i = static_cast<int>(vs[v].edges.size()) - 1; i >= 0; --i) {
        if (i >= static_cast<int>(vs[v].edges.size()))
            continue;

        const size_t e = vs[v].edges[i];

        if (completed(e) || es[e].kind == EdgeKind::loose)
            continue;

        if (is_horizontal(e))
            horz.push_back(e);

        if (v == es[e].vb) {
            if (!vs[v].inner_lm)
                add_active(e);
        } else if (!is_horizontal(e)) {
            triangulate_fan(e, es[e].vb, vs[v].pt[1], es[e].kind == EdgeKind::ascend);
        }
    }
}

bool Delaunay::sweep(const std::vector<size_t>& order) {

    int64_t curr_y = vs[order[0]].pt[1];

    for (size_t v : order) {
        if (vs[v].edges.empty())
            continue;

        if (vs[v].pt[1] != curr_y) {
            if (!sweep_loc_mins(curr_y))
                return false;

            sweep_horizontals(curr_y, false);
            curr_y = vs[v].pt[1];
        }

        sweep_vertex(v);

        if (vs[v].inner_lm)
            loc_mins.push_back(v);
    }

    sweep_horizontals(curr_y, true);

    return true;
}

void Delaunay::legalize() {

    const size_t max_flips = 64 * vs.size() + 4096;

    for (size_t flips = 0; flips < max_flips && !pending.empty(); ++flips) {
        const size_t e = pending.back();
        pending.pop_back();

        force_legal(e);
    }
}

std::array<std::array<int64_t, 2>, 3> Delaunay::tri_points(const Tri& t) const {

    const Edge& e0 = es[t.edges[0]];
    const Edge& e1 = es[t.edges[1]];
    const std::array<int64_t, 2> p0 = vs[e0.vl].pt;
    const std::array<int64_t, 2> p1 = vs[e0.vr].pt;
    const std::array<int64_t, 2> p2 = vs[e1.vl].pt == p0 || vs[e1.vl].pt == p1 ? vs[e1.vr].pt : vs[e1.vl].pt;

    return {p0, p1, p2};
}

std::vector<std::array<std::array<int64_t, 2>, 3>> Delaunay::triangles() const {

    std::vector<std::array<std::array<int64_t, 2>, 3>> res;
    res.reserve(ts.size());

    for (const Tri& t : ts) {
        std::array<std::array<int64_t, 2>, 3> p = tri_points(t);
        const int sign = cross_sign(p[0], p[1], p[2]);

        if (sign == 0)
            continue;

        if (sign < 0)
            std::swap(p[0], p[2]);

        res.push_back(p);
    }

    return res;
}

std::vector<std::array<std::array<int64_t, 2>, 3>> Delaunay::execute(const std::vector<std::vector<std::array<int64_t, 2>>>& paths) {

    if (!add_paths(paths))
        return {};

    if (vs[lowermost].inner_lm)
        flip_winding();

    loc_mins.clear();

    std::vector<size_t> order(vs.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return sweep_before(vs[a].pt, vs[b].pt);
    });

    merge_duplicates(order);

    if (!sweep(order))
        return {};

    legalize();

    return triangles();
}

// ═══════════════════════════════════════════════════════════════════════════
// Triangulation
// ═══════════════════════════════════════════════════════════════════════════

/// Centered integer scaling frame keeping all coordinates within the range of Int128.
CdtFrame cdt_frame(
    const std::vector<std::pair<double, double>>& border_2d,
    const std::vector<std::vector<std::pair<double, double>>>& holes_2d
) {

    double lo_x = 1e300;
    double hi_x = -1e300;
    double lo_y = 1e300;
    double hi_y = -1e300;

    for (const std::pair<double, double>& p : border_2d) {
        lo_x = std::min(lo_x, p.first);
        hi_x = std::max(hi_x, p.first);
        lo_y = std::min(lo_y, p.second);
        hi_y = std::max(hi_y, p.second);
    }

    for (const std::vector<std::pair<double, double>>& hole : holes_2d)
        for (const std::pair<double, double>& p : hole) {
            lo_x = std::min(lo_x, p.first);
            hi_x = std::max(hi_x, p.first);
            lo_y = std::min(lo_y, p.second);
            hi_y = std::max(hi_y, p.second);
        }

    if (lo_x > hi_x)
        return CdtFrame{};

    CdtFrame frame;
    frame.cx = 0.5 * (lo_x + hi_x);
    frame.cy = 0.5 * (lo_y + hi_y);
    const double half_span = std::max({hi_x - frame.cx, hi_y - frame.cy, 1e-30});
    const double exp10 =
        std::clamp(std::floor(std::log10(TARGET_INT_SPAN / half_span)), -12.0, 18.0);
    frame.scale = std::pow(10.0, exp10);

    return frame;
}

/// Nudges hole vertices no other ring shares into the hole, off the rows of the border and of
/// the holes before it: a hole that starts on a row is not seen from that row by the others.
std::vector<std::vector<std::pair<double, double>>> shift_hole_rows(
    const std::vector<std::pair<double, double>>& border_2d,
    const std::vector<std::vector<std::pair<double, double>>>& holes_2d,
    const CdtFrame& frame
) {
    std::unordered_set<int64_t> used_ys;
    std::unordered_set<std::array<int64_t, 2>, Point64Hash> used_pts;
    for (const std::pair<double, double>& p : border_2d) {
        const std::array<int64_t, 2> ip = to_point64(p, frame);
        used_ys.insert(ip[1]);
        used_pts.insert(ip);
    }

    std::unordered_map<std::array<int64_t, 2>, size_t, Point64Hash> last_hole;
    for (size_t h = 0; h < holes_2d.size(); ++h) {
        for (const std::pair<double, double>& p : holes_2d[h]) {
            const std::array<int64_t, 2> ip = to_point64(p, frame);
            const std::unordered_map<std::array<int64_t, 2>, size_t, Point64Hash>::iterator
                hit = last_hole.find(ip);
            if (hit != last_hole.end() && hit->second != h)
                used_pts.insert(ip);
            last_hole[ip] = h;
        }
    }

    std::vector<std::vector<std::pair<double, double>>> holes = holes_2d;
    for (std::vector<std::pair<double, double>>& hole : holes) {
        double mean_y = 0.0;
        for (const std::pair<double, double>& p : hole)
            mean_y += p.second;
        if (!hole.empty())
            mean_y /= static_cast<double>(hole.size());

        for (std::pair<double, double>& p : hole) {
            const std::array<int64_t, 2> ip = to_point64(p, frame);
            if (used_pts.count(ip) > 0 || used_ys.count(ip[1]) == 0)
                continue;
            int64_t step = -1;
            if (mean_y > p.second)
                step = 1;
            int64_t row = ip[1] + step;
            while (used_ys.count(row) > 0)
                row += step;
            p.second = frame.cy + static_cast<double>(row) / frame.scale;
        }
        for (const std::pair<double, double>& p : hole) {
            const std::array<int64_t, 2> ip = to_point64(p, frame);
            used_ys.insert(ip[1]);
            used_pts.insert(ip);
        }
    }
    return holes;
}

/// Integer ring, closing duplicate dropped.
std::vector<std::array<int64_t, 2>> to_path64(
    const std::vector<std::pair<double, double>>& pts,
    const CdtFrame& frame
) {

    std::vector<std::array<int64_t, 2>> path;
    path.reserve(pts.size());

    for (const std::pair<double, double>& p : pts)
        path.push_back(to_point64(p, frame));

    if (path.size() > 1 && path.front() == path.back())
        path.pop_back();

    return path;
}

/// Index of every integer point in the flat list [border..., hole0..., hole1...], first occurrence wins.
std::unordered_map<std::array<int64_t, 2>, int, Point64Hash> index_map(
    const std::vector<std::pair<double, double>>& border_2d,
    const std::vector<std::vector<std::pair<double, double>>>& holes_2d,
    const CdtFrame& frame
) {

    std::unordered_map<std::array<int64_t, 2>, int, Point64Hash> indices;
    int index = 0;

    for (const std::pair<double, double>& p : border_2d) {
        indices.emplace(to_point64(p, frame), index);
        ++index;
    }

    for (const std::vector<std::pair<double, double>>& hole : holes_2d)
        for (const std::pair<double, double>& p : hole) {
            indices.emplace(to_point64(p, frame), index);
            ++index;
        }

    return indices;
}

/// Exact even-odd test of triangle centroid `(cx3 / 3, cy3 / 3)` against integer ring `poly`.
bool inside_path64_centroid3(
    const std::array<std::array<int64_t, 2>, 3>& tri,
    const std::vector<std::array<int64_t, 2>>& poly
) {

    const int64_t cx3 = tri[0][0] + tri[1][0] + tri[2][0];
    const int64_t cy3 = tri[0][1] + tri[1][1] + tri[2][1];
    bool inside = false;
    const size_t n = poly.size();
    size_t j = n - 1;

    for (size_t i = 0; i < n; ++i) {
        const int64_t yi3 = 3 * poly[i][1];
        const int64_t yj3 = 3 * poly[j][1];

        if ((yi3 > cy3) != (yj3 > cy3)) {
            const int64_t dy = poly[j][1] - poly[i][1];
            const int64_t dx = poly[j][0] - poly[i][0];
            const Int128 lhs = Int128(cx3 - 3 * poly[i][0]) * dy;
            const Int128 rhs = Int128(cy3 - yi3) * dx;

            if (dy > 0) {
                if (lhs < rhs)
                    inside = !inside;
            } else if (lhs > rhs) {
                inside = !inside;
            }
        }

        j = i;
    }

    return inside;
}

/// Integer bounding box `(lo_x, lo_y, hi_x, hi_y)` of a ring.
std::array<int64_t, 4> path_box(const std::vector<std::array<int64_t, 2>>& poly) {

    std::array<int64_t, 4> box = {INT64_MAX, INT64_MAX, INT64_MIN, INT64_MIN};

    for (const std::array<int64_t, 2>& p : poly) {
        box[0] = std::min(box[0], p[0]);
        box[1] = std::min(box[1], p[1]);
        box[2] = std::max(box[2], p[0]);
        box[3] = std::max(box[3], p[1]);
    }

    return box;
}

/// True when the centroid of tri can lie inside box.
bool centroid_in_box(
    const std::array<std::array<int64_t, 2>, 3>& tri,
    const std::array<int64_t, 4>& box
) {

    const int64_t cx3 = tri[0][0] + tri[1][0] + tri[2][0];
    const int64_t cy3 = tri[0][1] + tri[1][1] + tri[2][1];

    return cx3 >= 3 * box[0] && cx3 <= 3 * box[2] && cy3 >= 3 * box[1] && cy3 <= 3 * box[3];
}

/// A triangle lies in a hole when its centroid, unrounded, is outside the border or inside a hole.
bool inside_hole(
    const std::array<std::array<int64_t, 2>, 3>& tri,
    const std::vector<std::vector<std::array<int64_t, 2>>>& paths,
    const std::vector<std::array<int64_t, 4>>& boxes
) {

    if (!centroid_in_box(tri, boxes[0]) || !inside_path64_centroid3(tri, paths[0]))
        return true;

    for (size_t h = 1; h < paths.size(); ++h)
        if (centroid_in_box(tri, boxes[h]) && inside_path64_centroid3(tri, paths[h]))
            return true;

    return false;
}

/// Drop the triangles the sweep filled inside the holes; edge midpoints are not tested because valid triangles touch the hole rings.
void remove_hole_triangles(
    std::vector<std::array<std::array<int64_t, 2>, 3>>& tris,
    const std::vector<std::vector<std::array<int64_t, 2>>>& paths
) {

    std::vector<std::array<int64_t, 4>> boxes;

    for (const std::vector<std::array<int64_t, 2>>& path : paths)
        boxes.push_back(path_box(path));

    std::vector<std::array<std::array<int64_t, 2>, 3>> kept;
    kept.reserve(tris.size());

    for (const std::array<std::array<int64_t, 2>, 3>& tri : tris)
        if (!inside_hole(tri, paths, boxes))
            kept.push_back(tri);

    tris = kept;
}

/// Corner indices into the flat list, triangles with an unknown corner dropped.
std::vector<std::array<int, 3>> to_indices(
    const std::vector<std::array<std::array<int64_t, 2>, 3>>& tris,
    const std::unordered_map<std::array<int64_t, 2>, int, Point64Hash>& indices
) {

    std::vector<std::array<int, 3>> out;
    out.reserve(tris.size());

    for (const std::array<std::array<int64_t, 2>, 3>& tri : tris) {
        std::array<int, 3> f = {0, 0, 0};
        bool known = true;

        for (int k = 0; k < 3; ++k) {
            const auto it = indices.find(tri[k]);

            if (it == indices.end())
                known = false;
            else
                f[k] = it->second;
        }

        if (known)
            out.push_back(f);
    }

    return out;
}

// ═══════════════════════════════════════════════════════════════════════════
// Mesh assembly
// ═══════════════════════════════════════════════════════════════════════════
/// Polyline points without the closing duplicate.
std::vector<Point> strip_close(const Polyline& polyline) {

    std::vector<Point> pts = polyline.get_points();

    if (pts.size() > 1) {
        const Point& f = pts.front();
        const Point& b = pts.back();

        if (std::abs(f[0] - b[0]) < 1e-12 && std::abs(f[1] - b[1]) < 1e-12 && std::abs(f[2] - b[2]) < 1e-12)
            pts.pop_back();
    }

    return pts;
}

/// Signed area of a 2D ring, positive when counter-clockwise.
double signed_area(const std::vector<std::pair<double, double>>& pts) {

    double area = 0.0;
    const size_t n = pts.size();

    for (size_t i = 0; i < n; ++i) {
        const size_t j = (i + 1) % n;

        area += pts[i].first * pts[j].second - pts[j].first * pts[i].second;
    }

    return area * 0.5;
}

/// Index of the polyline with the largest bounding-box diagonal.
size_t border_index(const std::vector<Polyline>& polylines) {

    size_t border = 0;
    double max_diag = 0.0;

    for (size_t i = 0; i < polylines.size(); ++i) {
        const std::vector<Point> pts = polylines[i].get_points();

        if (pts.size() < 3)
            continue;

        Point lo = pts[0];
        Point hi = pts[0];

        for (const Point& p : pts)
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }

        const double diag = lo.distance(hi);

        if (diag > max_diag) {
            max_diag = diag;
            border = i;
        }
    }

    return border;
}

/// Plane coordinates of the points in the frame (origin, xaxis, yaxis).
std::vector<std::pair<double, double>> project_2d(
    const std::vector<Point>& pts,
    const Point& origin,
    const Vector& xaxis,
    const Vector& yaxis
) {

    std::vector<std::pair<double, double>> out;
    out.reserve(pts.size());

    for (const Point& p : pts) {
        const double dx = p[0] - origin[0];
        const double dy = p[1] - origin[1];
        const double dz = p[2] - origin[2];

        out.push_back({dx * xaxis[0] + dy * xaxis[1] + dz * xaxis[2], dx * yaxis[0] + dy * yaxis[1] + dz * yaxis[2]});
    }

    return out;
}

/// Ear triangles for border vertices no triangle touches, so every vertex is drawn.
void cover_missing(std::vector<std::array<size_t, 3>>& tri_list, const std::vector<size_t>& vkeys, size_t n) {

    std::unordered_set<size_t> covered;

    for (const std::array<size_t, 3>& t : tri_list)
        covered.insert(t.begin(), t.end());

    for (size_t m = 0; m < n; ++m)
        if (!covered.count(vkeys[m]))
            tri_list.push_back({vkeys[(m + n - 1) % n], vkeys[m], vkeys[(m + 1) % n]});
}

/// One face over the border with the holes as face holes, or one face per triangle under LAIKA_CONFIG.explode_mesh_faces.
Mesh build_mesh(
    const std::vector<Point>& border,
    const std::vector<std::vector<Point>>& holes,
    const std::vector<std::array<int, 3>>& tris
) {

    Mesh mesh;
    std::vector<size_t> vkeys;

    for (const Point& p : border)
        vkeys.push_back(mesh.add_vertex(p));

    for (const std::vector<Point>& hole : holes)
        for (const Point& p : hole)
            vkeys.push_back(mesh.add_vertex(p));

    if (LAIKA_CONFIG.explode_mesh_faces) {
        for (const std::array<int, 3>& t : tris)
            mesh.add_face({vkeys[t[0]], vkeys[t[1]], vkeys[t[2]]});

        return mesh;
    }

    const std::vector<size_t> ring(vkeys.begin(), vkeys.begin() + border.size());
    const std::optional<size_t> fkey = mesh.add_face(ring);

    if (!fkey.has_value())
        return mesh;

    std::vector<std::array<size_t, 3>> tri_list;

    for (const std::array<int, 3>& t : tris) {
        const std::array<size_t, 3> f = {vkeys[t[0]], vkeys[t[1]], vkeys[t[2]]};

        if (f[0] != f[1] && f[1] != f[2] && f[2] != f[0])
            tri_list.push_back(f);
    }

    if (holes.empty()) {
        cover_missing(tri_list, vkeys, border.size());
    } else {
        std::vector<std::vector<size_t>> hole_rings;
        size_t off = border.size();

        for (const std::vector<Point>& hole : holes) {
            hole_rings.emplace_back(vkeys.begin() + off, vkeys.begin() + off + hole.size());
            off += hole.size();
        }

        mesh.set_face_holes(fkey.value(), hole_rings);
    }

    mesh.set_face_triangulation(fkey.value(), tri_list);

    return mesh;
}

/// Computes the 2D cross product `(b - a) x (c - a)` in double precision.
double cross2d_double(
    const std::pair<double, double>& a,
    const std::pair<double, double>& b,
    const std::pair<double, double>& c
) {
    return (b.first - a.first) * (c.second - a.second)
        - (b.second - a.second) * (c.first - a.first);
}

/// Computes centered signed area of 2D polygon `pts`.
double signed_area_double(const std::vector<std::pair<double, double>>& pts) {
    if (pts.size() < 3)
        return 0.0;
    const std::pair<double, double>& o = pts[0];
    double sum = 0.0;
    for (size_t i = 1; i + 1 < pts.size(); ++i)
        sum += cross2d_double(o, pts[i], pts[i + 1]);
    return 0.5 * sum;
}

/// Computes total unsigned triangle area of `tris` over `pts`.
double triangles_area_double(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<std::array<int, 3>>& tris
) {
    double sum = 0.0;
    for (const std::array<int, 3>& t : tris)
        sum += 0.5 * std::abs(cross2d_double(pts[t[0]], pts[t[1]], pts[t[2]]));
    return sum;
}

/// Returns true when non-adjacent segments of `pts` cross strictly in their interiors.
bool border_has_self_crossing_double(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<int>& ring
) {
    const size_t n = ring.size();
    for (size_t i = 0; i < n; ++i) {
        const std::pair<double, double>& a0 = pts[ring[i]];
        const std::pair<double, double>& a1 = pts[ring[(i + 1) % n]];
        const double ax_lo = std::min(a0.first, a1.first);
        const double ax_hi = std::max(a0.first, a1.first);
        const double ay_lo = std::min(a0.second, a1.second);
        const double ay_hi = std::max(a0.second, a1.second);
        for (size_t j = i + 2; j < n; ++j) {
            if (i == 0 && j + 1 == n)
                continue;
            const std::pair<double, double>& b0 = pts[ring[j]];
            const std::pair<double, double>& b1 = pts[ring[(j + 1) % n]];
            if (ax_hi < std::min(b0.first, b1.first) || std::max(b0.first, b1.first) < ax_lo
                || ay_hi < std::min(b0.second, b1.second) || std::max(b0.second, b1.second) < ay_lo)
                continue;
            const double dax = a1.first - a0.first;
            const double day = a1.second - a0.second;
            const double dbx = b1.first - b0.first;
            const double dby = b1.second - b0.second;
            const double det = dax * (-dby) - day * (-dbx);
            if (std::abs(det) <= 1e-30)
                continue;
            const double rx = b0.first - a0.first;
            const double ry = b0.second - a0.second;
            const double ta = (rx * (-dby) - ry * (-dbx)) / det;
            const double tb = (dax * ry - day * rx) / det;
            if (ta > 1e-8 && ta < 1.0 - 1e-8 && tb > 1e-8 && tb < 1.0 - 1e-8)
                return true;
        }
    }
    return false;
}

/// Returns true when `p` lies inside or on the boundary of counter-clockwise triangle `(a, b, c)`.
bool point_in_ccw_tri_double(
    const std::pair<double, double>& a,
    const std::pair<double, double>& b,
    const std::pair<double, double>& c,
    const std::pair<double, double>& p
) {
    if (p.first < std::min({a.first, b.first, c.first})
        || p.first > std::max({a.first, b.first, c.first})
        || p.second < std::min({a.second, b.second, c.second})
        || p.second > std::max({a.second, b.second, c.second}))
        return false;
    return cross2d_double(a, b, p) >= 0.0
        && cross2d_double(b, c, p) >= 0.0
        && cross2d_double(c, a, p) >= 0.0;
}

/// Evaluates ear quality of `ring[idx]` in `pts`, returning `-1.0` when invalid or blocked.
double ear_quality_at(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<int>& ring,
    size_t idx,
    bool allow_flat
) {
    const size_t n = ring.size();
    const int ia = ring[(idx + n - 1) % n];
    const int ib = ring[idx];
    const int ic = ring[(idx + 1) % n];
    const std::pair<double, double>& a = pts[ia];
    const std::pair<double, double>& b = pts[ib];
    const std::pair<double, double>& c = pts[ic];
    const double area2 = cross2d_double(a, b, c);
    if (area2 < 0.0 || (!allow_flat && area2 <= 0.0))
        return -1.0;
    if (area2 == 0.0)
        return 0.0;
    for (size_t k = 0; k < n; ++k) {
        const int ip = ring[k];
        if (ip == ia || ip == ib || ip == ic)
            continue;
        if (pts[ip] == a || pts[ip] == b || pts[ip] == c)
            continue;
        if (point_in_ccw_tri_double(
            a,
            b,
            c,
            pts[ip]
        ))
            return -1.0;
    }
    const double l2 = (b.first - a.first) * (b.first - a.first)
        + (b.second - a.second) * (b.second - a.second)
        + (c.first - b.first) * (c.first - b.first)
        + (c.second - b.second) * (c.second - b.second)
        + (a.first - c.first) * (a.first - c.first)
        + (a.second - c.second) * (a.second - c.second);
    return area2 / std::max(l2, 1e-300);
}

/// Selects the highest-quality valid ear in `ring`, refreshing `cached_q` only when exhausted.
size_t select_best_cached_ear(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<int>& ring,
    std::vector<double>& cached_q
) {
    size_t best = ring.size();
    double best_q = -1.0;
    for (size_t i = 0; i < ring.size(); ++i) {
        if (cached_q[i] > best_q) {
            best_q = cached_q[i];
            best = i;
        }
    }
    if (best < ring.size() && best_q >= 0.0)
        return best;
    best = ring.size();
    best_q = -1.0;
    for (size_t i = 0; i < ring.size(); ++i) {
        cached_q[i] = ear_quality_at(
            pts,
            ring,
            i,
            false
        );
        if (cached_q[i] > best_q) {
            best_q = cached_q[i];
            best = i;
        }
    }
    if (best < ring.size() && best_q >= 0.0)
        return best;
    for (size_t i = 0; i < ring.size(); ++i) {
        const double q = ear_quality_at(
            pts,
            ring,
            i,
            true
        );
        if (q >= 0.0)
            return i;
    }
    return ring.size();
}

/// Triangulates simple 2D polygon `pts` directly in double precision via cached ear-clipping.
std::vector<std::array<int, 3>> ear_clip_simple_border(
    const std::vector<std::pair<double, double>>& pts
) {
    std::vector<int> ring;
    ring.reserve(pts.size());
    for (size_t i = 0; i < pts.size(); ++i) {
        if (ring.empty() || pts[i] != pts[ring.back()])
            ring.push_back(static_cast<int>(i));
    }
    while (ring.size() > 1 && pts[ring.back()] == pts[ring.front()])
        ring.pop_back();
    if (ring.size() < 3 || border_has_self_crossing_double(pts, ring))
        return {};

    double signed_sum = 0.0;
    for (size_t i = 1; i + 1 < ring.size(); ++i)
        signed_sum += cross2d_double(pts[ring[0]], pts[ring[i]], pts[ring[i + 1]]);
    if (signed_sum < 0.0)
        std::reverse(ring.begin(), ring.end());

    std::vector<double> cached_q(ring.size(), -1.0);
    for (size_t i = 0; i < ring.size(); ++i)
        cached_q[i] = ear_quality_at(
            pts,
            ring,
            i,
            false
        );

    std::vector<std::array<int, 3>> out;
    out.reserve(ring.size() - 2);
    while (ring.size() > 3) {
        const size_t best = select_best_cached_ear(pts, ring, cached_q);
        if (best == ring.size())
            return {};
        const size_t n = ring.size();
        out.push_back({ring[(best + n - 1) % n], ring[best], ring[(best + 1) % n]});
        ring.erase(ring.begin() + static_cast<ptrdiff_t>(best));
        cached_q.erase(cached_q.begin() + static_cast<ptrdiff_t>(best));
        const size_t m = ring.size();
        const size_t prev_i = (best + m - 1) % m;
        const size_t next_i = best % m;
        cached_q[prev_i] = ear_quality_at(
            pts,
            ring,
            prev_i,
            false
        );
        cached_q[next_i] = ear_quality_at(
            pts,
            ring,
            next_i,
            false
        );
    }
    out.push_back({ring[0], ring[1], ring[2]});
    return out;
}

/// Swept triangles of a border with holes as indices into the flat list, not yet checked.
std::vector<std::array<int, 3>> swept_triangles(
    const std::vector<std::pair<double, double>>& border_2d,
    const std::vector<std::vector<std::pair<double, double>>>& holes_2d
) {
    const CdtFrame frame = cdt_frame(border_2d, holes_2d);
    const std::vector<std::vector<std::pair<double, double>>> holes =
        shift_hole_rows(border_2d, holes_2d, frame);
    std::vector<std::vector<std::array<int64_t, 2>>> paths;
    paths.push_back(to_path64(border_2d, frame));
    for (const std::vector<std::pair<double, double>>& hole : holes)
        paths.push_back(to_path64(hole, frame));

    Delaunay delaunay;
    std::vector<std::array<std::array<int64_t, 2>, 3>> tris = delaunay.execute(paths);
    if (!holes.empty())
        remove_hole_triangles(tris, paths);
    return to_indices(tris, index_map(border_2d, holes, frame));
}

/// Squared distance from `p` to the segment `(a, b)`, its nearest parameter in `t`.
double segment_distance_sqr(
    const std::pair<double, double>& p,
    const std::pair<double, double>& a,
    const std::pair<double, double>& b,
    double& t
) {
    const double dx = b.first - a.first;
    const double dy = b.second - a.second;
    const double len2 = dx * dx + dy * dy;
    t = 0.0;
    if (len2 > 0.0)
        t = std::clamp(((p.first - a.first) * dx + (p.second - a.second) * dy) / len2, 0.0, 1.0);
    const double ex = p.first - (a.first + t * dx);
    const double ey = p.second - (a.second + t * dy);
    return ex * ex + ey * ey;
}

/// True when the segments `(a, b)` and `(p, q)` cross strictly inside both, `t` along `(a, b)`.
bool crossing_parameter(
    const std::pair<double, double>& a,
    const std::pair<double, double>& b,
    const std::pair<double, double>& p,
    const std::pair<double, double>& q,
    double& t
) {
    const double da = cross2d_double(p, q, a);
    const double db = cross2d_double(p, q, b);
    const double dp = cross2d_double(a, b, p);
    const double dq = cross2d_double(a, b, q);
    if (da * db >= 0.0 || dp * dq >= 0.0)
        return false;
    t = da / (da - db);
    return true;
}

/// Adds the crossing of the segments `one` and `other`, each a (ring, place): of their four ends
/// the nearest to the crossing stands for it and is put into the segment it does not end.
void add_crossing(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<std::vector<int>>& rings,
    const std::pair<size_t, size_t>& one,
    const std::pair<size_t, size_t>& other,
    std::vector<std::tuple<size_t, size_t, double, int>>& touches
) {
    const std::vector<int>& ring_a = rings[one.first];
    const std::vector<int>& ring_b = rings[other.first];
    const int a0 = ring_a[one.second];
    const int a1 = ring_a[(one.second + 1) % ring_a.size()];
    const int b0 = ring_b[other.second];
    const int b1 = ring_b[(other.second + 1) % ring_b.size()];
    double t = 0.0;
    double u = 0.0;
    if (!crossing_parameter(pts[a0], pts[a1], pts[b0], pts[b1], t)
        || !crossing_parameter(pts[b0], pts[b1], pts[a0], pts[a1], u))
        return;
    const double away_a = std::min(t, 1.0 - t)
        * std::hypot(pts[a1].first - pts[a0].first, pts[a1].second - pts[a0].second);
    const double away_b = std::min(u, 1.0 - u)
        * std::hypot(pts[b1].first - pts[b0].first, pts[b1].second - pts[b0].second);
    int nearest_a = a0;
    if (t > 0.5)
        nearest_a = a1;
    int nearest_b = b0;
    if (u > 0.5)
        nearest_b = b1;
    if (away_b <= away_a)
        touches.emplace_back(one.first, one.second, t, nearest_b);
    else
        touches.emplace_back(other.first, other.second, u, nearest_a);
}

/// Adds where the vertex starting segment `v` and its two segments meet segment `k`.
void add_touches(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<std::vector<int>>& rings,
    const std::vector<std::pair<size_t, size_t>>& segs,
    size_t v,
    size_t k,
    double eps,
    std::vector<std::tuple<size_t, size_t, double, int>>& touches
) {
    const std::vector<int>& ring_v = rings[segs[v].first];
    const std::vector<int>& ring_k = rings[segs[k].first];
    const size_t place = segs[v].second;
    const size_t before = (place + ring_v.size() - 1) % ring_v.size();
    const size_t after_k = (segs[k].second + 1) % ring_k.size();
    const std::pair<double, double>& p0 = pts[ring_k[segs[k].second]];
    const std::pair<double, double>& p1 = pts[ring_k[after_k]];
    const bool same = segs[v].first == segs[k].first;
    double t = 0.0;
    if (!(same && (segs[k].second == place || segs[k].second == before))
        && segment_distance_sqr(pts[ring_v[place]], p0, p1, t) <= eps * eps)
        touches.emplace_back(segs[k].first, segs[k].second, t, ring_v[place]);
    for (const size_t s : {place, before}) {
        const std::pair<size_t, size_t> seg_s(segs[v].first, s);
        if (seg_s < segs[k])
            add_crossing(pts, rings, seg_s, segs[k], touches);
        else if (segs[k] < seg_s)
            add_crossing(pts, rings, segs[k], seg_s, touches);
    }
}

/// Where rings meet, as (ring, segment, parameter, vertex): a vertex within `eps` of a segment
/// it does not end, and for two crossing segments the end of the later one on the earlier.
std::vector<std::tuple<size_t, size_t, double, int>> ring_touches(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<std::vector<int>>& rings,
    double eps
) {
    std::vector<std::pair<size_t, size_t>> segs;
    std::vector<std::pair<double, size_t>> by_x;
    std::vector<std::pair<double, size_t>> starts;
    for (size_t r = 0; r < rings.size(); ++r) {
        for (size_t k = 0; k < rings[r].size(); ++k) {
            const double x0 = pts[rings[r][k]].first;
            const double x1 = pts[rings[r][(k + 1) % rings[r].size()]].first;
            by_x.emplace_back(x0, segs.size());
            starts.emplace_back(std::min(x0, x1), segs.size());
            segs.emplace_back(r, k);
        }
    }
    std::sort(by_x.begin(), by_x.end());
    std::sort(starts.begin(), starts.end());

    std::vector<std::tuple<size_t, size_t, double, int>> touches;
    std::vector<size_t> active;
    size_t next = 0;
    for (const std::pair<double, size_t>& vertex : by_x) {
        for (; next < starts.size() && starts[next].first <= vertex.first + eps; ++next)
            active.push_back(starts[next].second);
        for (size_t a = 0; a < active.size();) {
            const std::vector<int>& ring = rings[segs[active[a]].first];
            const size_t k = segs[active[a]].second;
            if (std::max(pts[ring[k]].first, pts[ring[(k + 1) % ring.size()]].first)
                < vertex.first - eps) {
                active[a] = active.back();
                active.pop_back();
                continue;
            }
            add_touches(pts, rings, segs, vertex.second, active[a], eps, touches);
            ++a;
        }
    }
    std::sort(touches.begin(), touches.end());
    touches.erase(std::unique(touches.begin(), touches.end()), touches.end());
    return touches;
}

/// Closed walks over the rings with every touching vertex put into the segment it touches; a
/// walk changes ring wherever its vertex is met again, so rings that meet are joined and a ring
/// that meets itself is parted.
std::vector<std::vector<int>> switched_walks(
    const std::vector<std::vector<int>>& rings,
    const std::map<std::pair<size_t, size_t>, std::vector<int>>& met
) {
    std::vector<int> vertex;
    std::vector<size_t> next;
    for (size_t r = 0; r < rings.size(); ++r) {
        const size_t first = vertex.size();
        for (size_t k = 0; k < rings[r].size(); ++k) {
            vertex.push_back(rings[r][k]);
            const std::map<std::pair<size_t, size_t>, std::vector<int>>::const_iterator hit =
                met.find({r, k});
            if (hit != met.end())
                vertex.insert(vertex.end(), hit->second.begin(), hit->second.end());
        }
        for (size_t i = first; i < vertex.size(); ++i)
            next.push_back(i + 1);
        next.back() = first;
    }
    std::map<int, std::vector<size_t>> places;
    for (size_t i = 0; i < vertex.size(); ++i)
        places[vertex[i]].push_back(i);
    std::vector<size_t> follow(vertex.size());
    for (const std::pair<const int, std::vector<size_t>>& place : places) {
        for (size_t j = 0; j < place.second.size(); ++j)
            follow[place.second[j]] = next[place.second[(j + 1) % place.second.size()]];
    }

    std::vector<std::vector<int>> walks;
    std::vector<bool> visited(vertex.size(), false);
    for (size_t i = 0; i < vertex.size(); ++i) {
        if (visited[i])
            continue;
        walks.emplace_back();
        for (size_t o = i; !visited[o]; o = follow[o]) {
            visited[o] = true;
            walks.back().push_back(vertex[o]);
        }
    }
    return walks;
}

/// Simple rings a walk falls into, cut wherever it comes back to a vertex.
std::vector<std::vector<int>> rings_cut_at_repeats(const std::vector<int>& walk) {
    std::vector<std::vector<int>> rings;
    std::vector<int> stack;
    std::unordered_map<int, size_t> seat;
    for (const int v : walk) {
        const std::unordered_map<int, size_t>::iterator hit = seat.find(v);
        if (hit == seat.end()) {
            seat[v] = stack.size();
            stack.push_back(v);
            continue;
        }
        const size_t from = hit->second;
        if (stack.size() - from >= 3)
            rings.emplace_back(stack.begin() + static_cast<ptrdiff_t>(from), stack.end());
        for (size_t i = from + 1; i < stack.size(); ++i)
            seat.erase(stack[i]);
        stack.resize(from + 1);
    }
    if (stack.size() >= 3)
        rings.push_back(stack);
    return rings;
}

/// True when `p` lies inside the ring `ring` of `pts`, by the crossings of a ray.
bool inside_ring(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<int>& ring,
    const std::pair<double, double>& p
) {
    bool inside = false;
    for (size_t i = 0; i < ring.size(); ++i) {
        const std::pair<double, double>& a = pts[ring[i]];
        const std::pair<double, double>& b = pts[ring[(i + 1) % ring.size()]];
        if ((a.second > p.second) != (b.second > p.second)
            && p.first < a.first
                + (p.second - a.second) * (b.first - a.first) / (b.second - a.second))
            inside = !inside;
    }
    return inside;
}

/// Signed area of the ring `ring` of `pts`.
double ring_area_double(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<int>& ring
) {
    std::vector<std::pair<double, double>> ring_pts;
    for (const int v : ring)
        ring_pts.push_back(pts[v]);
    return signed_area_double(ring_pts);
}

/// Adds the triangles of `lobe` less the `empty` lobes inside it, wound like `turn`; skipped
/// when its points and holes count `limit` or more: a retry no smaller than what failed.
void add_lobe_triangles(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<int>& lobe,
    const std::vector<std::vector<int>>& empty,
    double turn,
    size_t limit,
    std::vector<std::array<int, 3>>& out
) {
    std::vector<int> flat = lobe;
    std::vector<std::pair<double, double>> lobe_pts;
    for (const int v : lobe)
        lobe_pts.push_back(pts[v]);
    const std::unordered_set<int> own(lobe.begin(), lobe.end());
    std::vector<std::vector<std::pair<double, double>>> holes;
    for (const std::vector<int>& hole : empty) {
        size_t apart = 0;
        while (apart < hole.size() && own.count(hole[apart]) > 0)
            ++apart;
        if (apart == hole.size() || !inside_ring(pts, lobe, pts[hole[apart]]))
            continue;
        holes.emplace_back();
        for (const int v : hole)
            holes.back().push_back(pts[v]);
        flat.insert(flat.end(), hole.begin(), hole.end());
    }
    if (flat.size() + holes.size() >= limit)
        return;
    for (const std::array<int, 3>& t : cdt_triangulate(lobe_pts, holes)) {
        out.push_back({flat[t[0]], flat[t[1]], flat[t[2]]});
        if (cross2d_double(pts[flat[t[0]]], pts[flat[t[1]]], pts[flat[t[2]]]) * turn < 0.0)
            std::swap(out.back()[1], out.back()[2]);
    }
}

/// Rings of the flat list `pts` as indices, repeated neighbours dropped.
std::vector<std::vector<int>> index_rings(
    const std::vector<std::pair<double, double>>& pts,
    const std::vector<size_t>& sizes
) {
    std::vector<std::vector<int>> rings;
    size_t first = 0;
    for (const size_t size : sizes) {
        std::vector<int> ring;
        for (size_t i = first; i < first + size; ++i) {
            if (ring.empty() || pts[i] != pts[ring.back()])
                ring.push_back(static_cast<int>(i));
        }
        while (ring.size() > 1 && pts[ring.back()] == pts[ring.front()])
            ring.pop_back();
        first += size;
        if (ring.size() >= 3 || rings.empty())
            rings.push_back(ring);
    }
    return rings;
}

/// Triangles of rings that cross or touch closer than the integer grid tells apart: rounding
/// moves a point by up to 0.71 cells, so the rings are joined and parted where they come within
/// 2 cells of each other or of themselves; a lobe wound like the border is triangulated alone,
/// one wound the other way is a hole of the lobe around it.
std::vector<std::array<int, 3>> pinched_triangles(
    const std::vector<std::pair<double, double>>& border_2d,
    const std::vector<std::vector<std::pair<double, double>>>& holes_2d
) {
    std::vector<std::pair<double, double>> pts = border_2d;
    std::vector<size_t> sizes = {border_2d.size()};
    for (const std::vector<std::pair<double, double>>& hole : holes_2d) {
        pts.insert(pts.end(), hole.begin(), hole.end());
        sizes.push_back(hole.size());
    }
    const std::vector<std::vector<int>> rings = index_rings(pts, sizes);
    const double eps = 2.0 / cdt_frame(border_2d, holes_2d).scale;
    std::map<std::pair<size_t, size_t>, std::vector<int>> met;
    for (const std::tuple<size_t, size_t, double, int>& touch : ring_touches(pts, rings, eps))
        met[{std::get<0>(touch), std::get<1>(touch)}].push_back(std::get<3>(touch));
    if (met.empty())
        return {};

    const double turn = signed_area_double(border_2d);
    std::vector<std::vector<int>> filled;
    std::vector<std::vector<int>> empty;
    for (const std::vector<int>& walk : switched_walks(rings, met)) {
        for (const std::vector<int>& lobe : rings_cut_at_repeats(walk)) {
            const double area = ring_area_double(pts, lobe) * turn;
            if (area > 0.0)
                filled.push_back(lobe);
            else if (area < 0.0)
                empty.push_back(lobe);
        }
    }
    std::vector<std::array<int, 3>> out;
    for (const std::vector<int>& lobe : filled)
        add_lobe_triangles(
            pts,
            lobe,
            empty,
            turn,
            pts.size() + holes_2d.size(),
            out
        );
    return out;
}

} // namespace

// ═══════════════════════════════════════════════════════════════════════════
// RemeshCDT
// ═══════════════════════════════════════════════════════════════════════════
std::vector<std::array<int, 3>> cdt_triangulate(
    const std::vector<std::pair<double, double>>& border_2d,
    const std::vector<std::vector<std::pair<double, double>>>& holes_2d
) {
    const std::vector<std::array<int, 3>> out = swept_triangles(border_2d, holes_2d);
    std::vector<std::pair<double, double>> all = border_2d;
    double poly_area = std::abs(signed_area_double(border_2d));
    for (const std::vector<std::pair<double, double>>& hole : holes_2d) {
        all.insert(all.end(), hole.begin(), hole.end());
        poly_area -= std::abs(signed_area_double(hole));
    }
    const double mesh_area = triangles_area_double(all, out);
    if (poly_area <= 0.0 || std::abs(mesh_area - poly_area) <= 1e-2 * poly_area)
        return out;
    if (holes_2d.empty()) {
        const std::vector<std::array<int, 3>> ear = ear_clip_simple_border(border_2d);
        if (std::abs(triangles_area_double(border_2d, ear) - poly_area) <= 2e-2 * poly_area)
            return ear;
    }
    const std::vector<std::array<int, 3>> lobes = pinched_triangles(border_2d, holes_2d);
    if (std::abs(triangles_area_double(all, lobes) - poly_area) <= 1e-2 * poly_area)
        return lobes;
    return {};
}

std::vector<std::array<int, 3>> RemeshCDT::triangulate(const std::vector<Polyline>& polylines) {

    if (polylines.empty())
        return {};

    const std::vector<Point> border = strip_close(polylines[0]);

    if (border.size() < 3)
        return {};

    std::vector<std::pair<double, double>> border_2d;

    for (const Point& p : border)
        border_2d.push_back({p[0], p[1]});

    std::vector<std::vector<std::pair<double, double>>> holes_2d;

    for (size_t i = 1; i < polylines.size(); ++i) {
        std::vector<std::pair<double, double>> hole_2d;

        for (const Point& p : strip_close(polylines[i]))
            hole_2d.push_back({p[0], p[1]});

        holes_2d.push_back(hole_2d);
    }

    return cdt_triangulate(border_2d, holes_2d);
}

Mesh RemeshCDT::from_polylines(const std::vector<Polyline>& polylines, bool is_2d, bool is_first_boundary) {

    if (polylines.empty())
        return Mesh();

    const size_t border_idx = is_first_boundary || polylines.size() == 1 ? 0 : border_index(polylines);
    std::vector<Point> border = strip_close(polylines[border_idx]);

    if (border.size() < 3)
        return Mesh();

    std::vector<std::vector<Point>> holes;

    for (size_t i = 0; i < polylines.size(); ++i) {
        if (i == border_idx)
            continue;

        const std::vector<Point> hole = strip_close(polylines[i]);

        if (hole.size() >= 3)
            holes.push_back(hole);
    }

    Point origin(0.0, 0.0, 0.0);
    Vector xaxis(1.0, 0.0, 0.0);
    Vector yaxis(0.0, 1.0, 0.0);
    Vector zaxis(0.0, 0.0, 1.0);

    if (!is_2d) {
        std::vector<Point> all_pts = border;

        for (const std::vector<Point>& hole : holes)
            all_pts.insert(all_pts.end(), hole.begin(), hole.end());

        Polyline(all_pts).get_average_plane(origin, xaxis, yaxis, zaxis);
    }

    std::vector<std::pair<double, double>> border_2d = project_2d(border, origin, xaxis, yaxis);

    if (signed_area(border_2d) < 0.0) {
        std::reverse(border.begin(), border.end());
        std::reverse(border_2d.begin(), border_2d.end());
    }

    std::vector<std::vector<std::pair<double, double>>> holes_2d;

    for (std::vector<Point>& hole : holes) {
        std::vector<std::pair<double, double>> hole_2d = project_2d(hole, origin, xaxis, yaxis);

        if (signed_area(hole_2d) > 0.0) {
            std::reverse(hole.begin(), hole.end());
            std::reverse(hole_2d.begin(), hole_2d.end());
        }

        holes_2d.push_back(hole_2d);
    }

    return build_mesh(border, holes, cdt_triangulate(border_2d, holes_2d));
}

} // namespace laika_cpp
