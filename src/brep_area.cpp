#include "brep_area.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <utility>

namespace laika_cpp::brep_area {
namespace {

// ═══════════════════════════════════════════════════════════════════════════
// Quadrature
// ═══════════════════════════════════════════════════════════════════════════

constexpr double NODES[8] = {
    0.991455371120812639206854697526329,
    0.949107912342758524526189684047851,
    0.864864423359769072789712788640926,
    0.741531185599394439863864773280788,
    0.586087235467691130294144838258730,
    0.405845151377397166906606412076961,
    0.207784955007898467600689403773245,
    0.0
};
constexpr double KRONROD[8] = {
    0.022935322010529224963732008058970,
    0.063092092629978553290700663189204,
    0.104790010322250183839876322541518,
    0.140653259715525918745189590510238,
    0.169004726639267902826583426598550,
    0.190350578064785409913256402421014,
    0.204432940075298892414161999234649,
    0.209482141084727828012999174891714
};
constexpr double GAUSS[4] = {
    0.129484966168869693270611432679082,
    0.279705391489276667901467771423780,
    0.381830050505118944950369775488975,
    0.417959183673469387755102040816327
};

/// Gauss-Kronrod 7-15 on [a, b], halved until the two rules agree to `slack`.
double integral(
    const std::function<double(double)>& f,
    double a,
    double b,
    double slack,
    int depth = 0
) {

    const double c = 0.5 * (a + b);
    const double h = 0.5 * (b - a);
    double kronrod = KRONROD[7] * f(c);
    double gauss = GAUSS[3] * f(c);

    for (int i = 0; i < 7; ++i) {
        const double pair = f(c - h * NODES[i]) + f(c + h * NODES[i]);
        kronrod += KRONROD[i] * pair;

        if (i % 2 == 1)
            gauss += GAUSS[i / 2] * pair;
    }

    if (std::abs(kronrod - gauss) * std::abs(h) <= slack || depth >= 24)
        return kronrod * h;

    return integral(
        f,
        a,
        c,
        0.5 * slack,
        depth + 1
    ) +
        integral(
            f,
            c,
            b,
            0.5 * slack,
            depth + 1
        );
}

/// Return the area of a surface per unit of its parameters at (u, v).
double density(const Surface& s, double u, double v) {

    const std::vector<Vector> d = s.evaluate(u, v, 1);

    return d[2].cross(d[1]).magnitude();
}

/// Area density along a line of constant v.
struct RowDensity {
    const Surface& surface; // Surface of the face.
    double v; // Second parameter of the line.

    /// Return the density at u.
    double operator()(double u) const {
        return density(surface, u, v);
    }
};

/// Area swept to the left of a pcurve per unit of its parameter.
struct SweptDensity {
    const Surface& surface; // Surface of the face.
    const Curve2d& curve; // Pcurve to integrate along.
    double left; // First parameter the area is measured from.
    double slack; // Tolerance of the integral along u.

    /// Return the density at t.
    double operator()(double t) const {

        const std::vector<Vector> c = curve.evaluate(t, 1);

        if (c[1][1] == 0.0)
            return 0.0;

        return c[1][1] *
            integral(
                RowDensity{surface, c[0][1]},
                left,
                c[0][0],
                slack
            );
    }
};

// ═══════════════════════════════════════════════════════════════════════════
// Boundary
// ═══════════════════════════════════════════════════════════════════════════

/// One pcurve of the boundary with the sign of its direction.
struct Piece {
    Curve2d curve; // Pcurve or closing segment.
    double sign; // 1 along the loop, -1 against it.
};

/// One use of an edge with its ends in the direction of the loop.
struct Walk {
    Curve2d curve; // Pcurve of the use.
    Point start; // Parameters where the use starts.
    Point end; // Parameters where the use ends.
    int first_vertex; // Vertex where the use starts.
    int last_vertex; // Vertex where the use ends.
    double sign; // 1 along the edge, -1 against it.
};

/// Return a use of an edge on one of its pcurves.
Walk walk_of(const BRep& b, const BRepRef& r, const BRepCurveOnSurface& image) {

    const BRepEdge& e = b.m_edges[r.index];
    const bool reversed = r.orientation == BRepOrientation::Reversed;
    const Curve2d curve = b.pcurve(image, image.curve_2d_index_2 >= 0 && reversed);
    const std::pair<double, double> domain = curve.domain();
    const Point low = curve.point_at(domain.first);
    const Point high = curve.point_at(domain.second);

    if (reversed)
        return {curve, high, low, e.end_vertex, e.start_vertex, -1.0};

    return {curve, low, high, e.start_vertex, e.end_vertex, 1.0};
}

/// Append the segment between two pcurve ends where it lies at their vertex.
void close_gap(
    const BRep& b,
    const Surface& s,
    const Point& from,
    const Point& to,
    int vertex,
    std::vector<Piece>& pieces
) {

    const BRepVertex& v = b.m_vertices[vertex];
    const double gap = from.distance(to);

    if (gap <= 1e-14 * std::max({1.0, std::abs(to[0]), std::abs(to[1])}))
        return;

    const double off_from = s.point_at(from[0], from[1]).distance(v.point);
    const double off_to = s.point_at(to[0], to[1]).distance(v.point);
    const double u = 0.5 * (from[0] + to[0]);
    const double w = 0.5 * (from[1] + to[1]);

    if (s.point_at(u, w).distance(v.point) <=
        2.0 * std::max({v.tolerance, off_from, off_to}) + 1e-7)
        pieces.push_back({
            Curve2d::line(
                from[0],
                from[1],
                to[0],
                to[1]
            ),
            1.0
        });
}

/// Return whether a use bounds the face.
bool bounds_face(const BRepRef& r) {
    return r.orientation != BRepOrientation::Internal && r.orientation != BRepOrientation::External;
}

/// Append the closed boundary of a wire and extend the extent of the face by it.
void append_wire(
    const BRep& b,
    const BRepFace& f,
    const BRepRef& wire,
    std::vector<Piece>& pieces,
    double& left,
    double& scale
) {

    const Surface& s = b.m_surfaces[f.surface_index];
    Point first;
    Point last;
    int first_vertex = -1;
    int last_vertex = -1;

    for (const BRepRef& r : b.wire_edges(wire)) {
        if (!bounds_face(r))
            continue;

        for (const BRepCurveOnSurface& image : b.m_edges[r.index].pcurves) {
            if (image.surface_index != f.surface_index)
                continue;

            const Walk walk = walk_of(b, r, image);

            if (last_vertex < 0) {
                first = walk.start;
                first_vertex = walk.first_vertex;
            } else if (last_vertex == walk.first_vertex) {
                close_gap(
                    b,
                    s,
                    last,
                    walk.start,
                    walk.first_vertex,
                    pieces
                );
            }

            last = walk.end;
            last_vertex = walk.last_vertex;
            pieces.push_back({walk.curve, walk.sign});
            const AABB box = walk.curve.aabb();
            left = std::min(left, box.cx - box.hx);
            scale = std::max({scale, box.hx, box.hy});
        }
    }

    if (last_vertex >= 0 && last_vertex == first_vertex)
        close_gap(
            b,
            s,
            last,
            first,
            first_vertex,
            pieces
        );
}

/// Return the largest density at five points of every piece.
double largest_density(const Surface& s, const std::vector<Piece>& pieces) {

    double weight = 0.0;

    for (int i = 0; i < 5; ++i)
        for (const Piece& p : pieces) {
            const std::pair<double, double> domain = p.curve.domain();
            const double t = domain.first + (domain.second - domain.first) * (0.1 + 0.2 * i);
            const Point q = p.curve.point_at(t);
            weight = std::max(weight, density(s, q[0], q[1]));
        }

    return weight;
}

/// Return the ends of a pcurve and the knots between them.
std::vector<double> breaks_of(const Curve2d& curve) {

    const std::pair<double, double> domain = curve.domain();
    std::vector<double> breaks{domain.first, domain.second};

    if (curve.kind() == Curve::Kind::Nurbs)
        for (double k : curve.nurbs().m_nurbsknot)
            if (k > domain.first && k < domain.second)
                breaks.push_back(k);

    std::sort(breaks.begin(), breaks.end());

    return breaks;
}

}

double face(const BRep& b, int face_index, double tolerance) {

    const BRepFace& f = b.m_faces[face_index];
    const Surface& s = b.m_surfaces[f.surface_index];
    std::vector<Piece> pieces;
    double left = 1e300;
    double scale = 0.0;

    for (const BRepRef& wire : f.wires)
        append_wire(
            b,
            f,
            wire,
            pieces,
            left,
            scale
        );

    const double weight = largest_density(s, pieces);
    const double slack = tolerance * std::max(weight, 1e-300) * std::max(scale, 1e-300);
    double total = 0.0;

    for (const Piece& p : pieces) {
        const std::vector<double> breaks = breaks_of(p.curve);
        const SweptDensity swept{s, p.curve, left, slack};

        for (size_t i = 0; i + 1 < breaks.size(); ++i)
            if (breaks[i + 1] > breaks[i])
                total += p.sign *
                    integral(
                        swept,
                        breaks[i],
                        breaks[i + 1],
                        slack * scale
                    );
    }

    return std::abs(total);
}

double area(const BRep& b, double tolerance) {

    double total = 0.0;

    for (int i = 0; i < b.face_count(); ++i)
        total += face(b, i, tolerance);

    return total;
}

}
