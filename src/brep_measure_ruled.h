#pragma once

#include "brep_measure_plane.h"
#include "nurbsknot.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace laika_cpp::brep_measure::ruled {

// ═══════════════════════════════════════════════════════════════════════════
// Exact linear-v ruled radial-flux antiderivative
// ═══════════════════════════════════════════════════════════════════════════

constexpr std::array<double, 8> RULED_NODES = {
    0.09501250983763744,
    0.2816035507792589,
    0.4580167776572274,
    0.6178762444026438,
    0.7554044083550030,
    0.8656312023878318,
    0.9445750230732326,
    0.9894009349916499,
};

constexpr std::array<double, 8> RULED_WEIGHTS = {
    0.1894506104550685,
    0.1826034150449236,
    0.1691565193950025,
    0.1495959888165767,
    0.1246289712555339,
    0.0951585116824928,
    0.06225352393864789,
    0.02715245941175409,
};

/// Return true when active v-span sv has v-independent rational weights across all u controls.
inline bool weights_independent_of_v(const NurbsSurface& surface, int sv) {
    if (!surface.is_rational()) {
        return true;
    }
    if (sv < 0 || sv + 1 >= surface.cv_count(1)) {
        return false;
    }
    for (int i = 0; i < surface.cv_count(0); ++i) {
        if (surface.weight(i, sv) != surface.weight(i, sv + 1)) {
            return false;
        }
    }

    return true;
}

/// Degree-15 Legendre expansion and cumulative antiderivative prefix over one smooth u-panel.
struct Panel {
    double a = 0.0; // Lower u boundary of the panel.
    double b = 0.0; // Upper u boundary of the panel.
    double prefix = 0.0; // Cumulative antiderivative from u_knots.front() to a.
    std::array<double, 16> c{}; // Orthogonal Legendre coefficients c_0 .. c_15 on [-1, 1].
};

/// Evaluate analytical antiderivative int_{-1}^{tau} sum_{n=0}^{15} c_n P_n(t) dt at tau.
inline double evaluate_panel_antiderivative(const std::array<double, 16>& c, double tau) {
    std::array<double, 17> p{};
    p[0] = 1.0;
    p[1] = tau;
    for (int n = 2; n <= 16; ++n) {
        const size_t un = static_cast<size_t>(n);
        p[un] = ((2 * n - 1) * tau * p[un - 1] - (n - 1) * p[un - 2]) / static_cast<double>(n);
    }

    double phi = c[0] * (p[1] + 1.0);
    for (int n = 1; n <= 15; ++n) {
        const size_t un = static_cast<size_t>(n);
        phi += c[un] * (p[un + 1] - p[un - 1]) / static_cast<double>(2 * n + 1);
    }

    return phi;
}

/// Adaptive piecewise degree-16 Legendre u-antiderivative along one fixed v parameter line.
struct Line {
    bool ready = false; // True once adaptive construction has been attempted.
    bool valid = false; // True when every panel converged within certified tail tolerance.
    std::vector<Panel> panels; // Ordered non-overlapping u-panels covering [u_lo, u_hi].
    std::vector<double> ends; // Panel upper endpoints for binary search.
    double total = 0.0; // Full integral across [u_lo, u_hi].

    /// Project half * f(mid + half * t, v) onto Legendre modes 0 through 15.
    template <typename Eval>
    static bool sample_legendre(
        Eval& eval,
        double v,
        double a,
        double b,
        std::array<double, 16>& c,
        double& max_y
    ) {
        if (!eval.charge()) {
            return false;
        }
        const double mid = 0.5 * (a + b);
        const double half = 0.5 * (b - a);
        std::array<double, 8> even{};
        std::array<double, 8> odd{};
        max_y = 0.0;
        for (size_t k = 0; k < 8; ++k) {
            const double ym = half * eval.flux(mid - half * RULED_NODES[k], v);
            const double yp = half * eval.flux(mid + half * RULED_NODES[k], v);
            if (!std::isfinite(ym) || !std::isfinite(yp)) {
                return false;
            }
            max_y = std::max(max_y, std::max(std::abs(ym), std::abs(yp)));
            even[k] = RULED_WEIGHTS[k] * (yp + ym);
            odd[k] = RULED_WEIGHTS[k] * (yp - ym);
        }

        std::array<double, 8> p_prev{};
        std::array<double, 8> p_curr{};
        double s0 = 0.0;
        double s1 = 0.0;
        for (size_t k = 0; k < 8; ++k) {
            p_prev[k] = 1.0;
            p_curr[k] = RULED_NODES[k];
            s0 += even[k];
            s1 += odd[k] * p_curr[k];
        }
        c[0] = 0.5 * s0;
        c[1] = 1.5 * s1;

        for (int n = 2; n <= 15; ++n) {
            double sum = 0.0;
            for (size_t k = 0; k < 8; ++k) {
                const double next =
                    ((2 * n - 1) * RULED_NODES[k] * p_curr[k] - (n - 1) * p_prev[k]) /
                    static_cast<double>(n);
                p_prev[k] = p_curr[k];
                p_curr[k] = next;
                if (n % 2 == 0) {
                    sum += even[k] * next;
                } else {
                    sum += odd[k] * next;
                }
            }
            c[static_cast<size_t>(n)] = (static_cast<double>(n) + 0.5) * sum;
        }

        return true;
    }

    /// Recursively subdivide [a, b] until degree-15 Legendre tail coefficients vanish to tol.
    template <typename Eval>
    bool build_panel(
        Eval& eval,
        double v,
        double a,
        double b,
        double tol,
        int depth
    ) {
        std::array<double, 16> c{};
        double max_y = 0.0;
        const bool ok = sample_legendre(
            eval,
            v,
            a,
            b,
            c,
            max_y
        );
        if (!ok) {
            return false;
        }

        const double tail =
            std::abs(c[12]) + std::abs(c[13]) + std::abs(c[14]) + std::abs(c[15]);
        const double floor_tol = 64.0 * std::numeric_limits<double>::epsilon() * max_y;
        if (tail <= std::max(tol, floor_tol)) {
            panels.push_back({a, b, 0.0, c});
            return true;
        }

        const double mid = 0.5 * (a + b);
        if (depth >= 12 || !(mid > a && mid < b)) {
            return false;
        }

        const bool left = build_panel(
            eval,
            v,
            a,
            mid,
            tol * 0.5,
            depth + 1
        );
        if (!left) {
            return false;
        }
        return build_panel(
            eval,
            v,
            mid,
            b,
            tol * 0.5,
            depth + 1
        );
    }

    /// Populate panels and Kahan-compensated cumulative prefix integrals across u_knots.
    template <typename Eval>
    bool build(Eval& eval, const std::vector<double>& u_knots, double v) {
        ready = true;
        const double span_tol = 1e-14 / static_cast<double>(u_knots.size());
        for (size_t i = 1; i < u_knots.size(); ++i) {
            if (u_knots[i] <= u_knots[i - 1]) {
                continue;
            }
            const bool ok = build_panel(
                eval,
                v,
                u_knots[i - 1],
                u_knots[i],
                span_tol,
                0
            );
            if (!ok) {
                panels.clear();
                return false;
            }
        }
        if (panels.empty()) {
            return false;
        }

        double sum = 0.0;
        double comp = 0.0;
        ends.reserve(panels.size());
        for (Panel& panel : panels) {
            panel.prefix = sum;
            const double step = 2.0 * panel.c[0] - comp;
            const double next = sum + step;
            comp = (next - sum) - step;
            sum = next;
            ends.push_back(panel.b);
        }
        total = sum;
        valid = true;
        return true;
    }

    /// Evaluate cumulative antiderivative int_{u_lo}^{u} f(xi, v) dxi in O(log M) time.
    double at(double u) const {
        if (u <= panels.front().a) {
            return 0.0;
        }
        if (u >= panels.back().b) {
            return total;
        }

        const size_t idx = static_cast<size_t>(
            std::lower_bound(ends.begin(), ends.end(), u) - ends.begin()
        );
        const Panel& panel = panels[idx];
        if (u <= panel.a) {
            return panel.prefix;
        }
        if (u >= panel.b) {
            if (idx + 1 < panels.size()) {
                return panels[idx + 1].prefix;
            }
            return total;
        }

        const double mid = 0.5 * (panel.a + panel.b);
        const double half = 0.5 * (panel.b - panel.a);
        const double tau = std::clamp((u - mid) / half, -1.0, 1.0);
        return panel.prefix + evaluate_panel_antiderivative(panel.c, tau);
    }
};

/// Per-v-span linear-flux cache holding interior sample lines va and vb.
struct SpanCache {
    bool eligible = false; // True when v-span has constant weights along v.
    double v0 = 0.0; // Lower v-span knot boundary.
    double v1 = 0.0; // Upper v-span knot boundary.
    double va = 0.0; // Quarter-span interior v coordinate.
    double vb = 0.0; // Three-quarter-span interior v coordinate.
    Line line_a; // Lazy u-antiderivative along va.
    Line line_b; // Lazy u-antiderivative along vb.
};

/// Exact linear-v antiderivative cache across v-independent-weight spans of an order-2-in-v NURBS.
struct Primitive {
    std::vector<double> u_knots; // Active u-span boundaries covered by cached lines.
    std::vector<double> v_knots; // Distinct v-span boundaries of the surface.
    std::vector<SpanCache> spans; // Per-v-span caches.
    bool cropped = false; // True when u_knots was cropped to face trim hull.

    /// Initialize v-span eligibility metadata for an order-2-in-v surface.
    Primitive(const NurbsSurface& surface, const std::array<double, 4>& trim) {
        if (surface.order(1) != 2) {
            return;
        }
        u_knots = surface.get_span_vector(0);
        v_knots = surface.get_span_vector(1);
        if (u_knots.size() > 17 && !surface.is_closed(0)) {
            u_knots = plane::crop_span_knots(
                surface,
                0,
                trim[0],
                trim[1]
            );
            cropped = true;
        }
        if (u_knots.size() < 2 || v_knots.size() < 2) {
            return;
        }

        bool any_eligible = false;
        spans.resize(v_knots.size() - 1);
        for (size_t j = 0; j + 1 < v_knots.size(); ++j) {
            SpanCache& sc = spans[j];
            sc.v0 = v_knots[j];
            sc.v1 = v_knots[j + 1];
            if (!(sc.v1 > sc.v0)) {
                continue;
            }
            const int sv = nurbsknot::find_span(
                2,
                surface.cv_count(1),
                surface.m_nurbsknot[1],
                0.5 * (sc.v0 + sc.v1)
            );
            sc.eligible = weights_independent_of_v(surface, sv);
            sc.va = 0.75 * sc.v0 + 0.25 * sc.v1;
            sc.vb = 0.25 * sc.v0 + 0.75 * sc.v1;
            any_eligible = any_eligible || sc.eligible;
        }
        if (!any_eligible) {
            spans.clear();
        }
    }

    /// Locate v-span index for v when v lies unambiguously inside a single v-span, else -1.
    int locate_span(double v) const {
        if (spans.empty()) {
            return -1;
        }
        if (spans.size() == 1) {
            if (v >= spans[0].v0 && v <= spans[0].v1) {
                return 0;
            }
            return -1;
        }

        const size_t upper = static_cast<size_t>(
            std::upper_bound(v_knots.begin(), v_knots.end(), v) - v_knots.begin()
        );
        if (upper == 0 || upper >= v_knots.size()) {
            return -1;
        }
        const size_t idx = upper - 1;
        if (v > spans[idx].v0 && v < spans[idx].v1) {
            return static_cast<int>(idx);
        }

        return -1;
    }

    /// Evaluate int_{first}^{u} f(xi, v) dxi when v lies on an eligible linear-v span.
    template <typename Eval>
    bool evaluate(
        Eval& eval,
        double u,
        double first,
        double v,
        double& out
    ) {
        if (spans.empty() || !std::isfinite(u) || !std::isfinite(first) || !std::isfinite(v)) {
            return false;
        }
        if (std::min(u, first) < u_knots.front() || std::max(u, first) > u_knots.back()) {
            return false;
        }

        const int idx = locate_span(v);
        if (idx < 0) {
            return false;
        }
        SpanCache& sc = spans[static_cast<size_t>(idx)];
        if (!sc.eligible) {
            return false;
        }
        if (!sc.line_a.ready) {
            sc.line_a.build(eval, u_knots, sc.va);
            sc.line_b.build(eval, u_knots, sc.vb);
        }
        if (!sc.line_a.valid || !sc.line_b.valid || !eval.charge()) {
            return false;
        }

        const double da = sc.line_a.at(u) - sc.line_a.at(first);
        const double db = sc.line_b.at(u) - sc.line_b.at(first);
        const double t = (v - sc.va) / (sc.vb - sc.va);
        out = (1.0 - t) * da + t * db;
        return std::isfinite(out);
    }
};

}
