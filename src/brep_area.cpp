#include "brep_area.h"
#include <algorithm>
#include <cmath>
#include <functional>

namespace laika_cpp::brep_area {
namespace {

/// Gauss-Kronrod 7-15 on [a, b], halved until the two rules agree to `slack`.
double integral(const std::function<double(double)>& f, double a, double b, double slack, int depth = 0) {
    static const double x[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851, 0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
        0.586087235467691130294144838258730, 0.405845151377397166906606412076961, 0.207784955007898467600689403773245, 0.0};
    static const double wk[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204, 0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
        0.169004726639267902826583426598550, 0.190350578064785409913256402421014, 0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
    static const double wg[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780, 0.381830050505118944950369775488975, 0.417959183673469387755102040816327};
    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
    double kronrod = wk[7] * f(c), gauss = wg[3] * f(c);
    for (int i = 0; i < 7; ++i) {
        const double pair = f(c - h * x[i]) + f(c + h * x[i]);
        kronrod += wk[i] * pair;
        if (i % 2 == 1)
            gauss += wg[i / 2] * pair;
    }
    if (std::abs(kronrod - gauss) * std::abs(h) <= slack || depth >= 24)
        return kronrod * h;
    return integral(f, a, c, 0.5 * slack, depth + 1) + integral(f, c, b, 0.5 * slack, depth + 1);
}

}

double face(const BRep& b, int face_index, double tolerance) {
    const BRepFace& f = b.m_faces[face_index];
    const Surface& s = b.m_surfaces[f.surface_index];
    struct Piece {
        Curve2d curve;
        double sign;
    };
    std::vector<Piece> pieces;
    double left = 1e300, scale = 0.0;
    // Pcurves that end a vertex tolerance apart leave the loop open, and the area would depend on where the integral along u
    // starts: the segment between them closes it where it lies at their vertex, not where it would cross a whole period.
    const auto close = [&](const Point& from, const Point& to, int vertex) {
        const BRepVertex& v = b.m_vertices[vertex];
        const double gap = from.distance(to);
        if (gap <= 1e-14 * std::max({1.0, std::abs(to[0]), std::abs(to[1])}))
            return;
        const auto off = [&](const Point& q) { return s.point_at(q[0], q[1]).distance(v.point); };
        if (off(Point(0.5 * (from[0] + to[0]), 0.5 * (from[1] + to[1]), 0.0)) <= 2.0 * std::max({v.tolerance, off(from), off(to)}) + 1e-7)
            pieces.push_back({Curve2d::line(from[0], from[1], to[0], to[1]), 1.0});
    };
    for (const BRepRef& w : f.wires) {
        Point first, last;
        int first_vertex = -1, last_vertex = -1;
        for (const BRepRef& r : b.wire_edges(w)) {
            if (r.orientation == BRepOrientation::Internal || r.orientation == BRepOrientation::External)
                continue;
            const BRepEdge& e = b.m_edges[r.index];
            const bool reversed = r.orientation == BRepOrientation::Reversed;
            for (const BRepCurveOnSurface& use : e.pcurves) {
                if (use.surface_index != f.surface_index)
                    continue;
                const Curve2d curve = b.pcurve(use, use.curve_2d_index_2 >= 0 && reversed);
                const auto [t0, t1] = curve.domain();
                const Point start = curve.point_at(reversed ? t1 : t0);
                const int vertex = reversed ? e.end_vertex : e.start_vertex;
                if (last_vertex < 0)
                    first = start, first_vertex = vertex;
                else if (last_vertex == vertex)
                    close(last, start, vertex);
                last = curve.point_at(reversed ? t0 : t1);
                last_vertex = reversed ? e.start_vertex : e.end_vertex;
                pieces.push_back({curve, reversed ? -1.0 : 1.0});
                const AABB box = curve.aabb();
                left = std::min(left, box.cx - box.hx);
                scale = std::max({scale, box.hx, box.hy});
            }
        }
        if (last_vertex >= 0 && last_vertex == first_vertex)
            close(last, first, first_vertex);
    }
    const auto density = [&](double u, double v) {
        const std::vector<Vector> d = s.evaluate(u, v, 1);
        return d[2].cross(d[1]).magnitude();
    };
    double weight = 0.0;
    for (int i = 0; i < 5; ++i)
        for (const Piece& p : pieces) {
            const auto [t0, t1] = p.curve.domain();
            const Point q = p.curve.point_at(t0 + (t1 - t0) * (0.1 + 0.2 * i));
            weight = std::max(weight, density(q[0], q[1]));
        }
    const double slack = tolerance * std::max(weight, 1e-300) * std::max(scale, 1e-300);
    double total = 0.0;
    for (const Piece& p : pieces) {
        const auto [t0, t1] = p.curve.domain();
        // A NURBS pcurve is integrated span by span: its derivative breaks at the knots.
        std::vector<double> breaks{t0, t1};
        if (p.curve.kind() == Curve::Kind::Nurbs)
            for (double k : p.curve.nurbs().m_nurbsknot)
                if (k > t0 && k < t1)
                    breaks.push_back(k);
        std::sort(breaks.begin(), breaks.end());
        for (size_t i = 0; i + 1 < breaks.size(); ++i)
            if (breaks[i + 1] > breaks[i])
                total += p.sign * integral([&](double t) {
                    const std::vector<Vector> c = p.curve.evaluate(t, 1);
                    if (c[1][1] == 0.0)
                        return 0.0;
                    return c[1][1] * integral([&](double u) { return density(u, c[0][1]); }, left, c[0][0], slack);
                }, breaks[i], breaks[i + 1], slack * scale);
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
